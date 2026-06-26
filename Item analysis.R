# =============================================================================
# Polytomous IRT Analysis — Shiny App
# Production-ready single-file version
#
# Dependencies (pin with renv):
#   shiny, mirt, ggplot2, DT, shinythemes, dplyr, tibble,
#   tidyr, ggrepel, psych, polycor
# =============================================================================

# ── 0. Packages ---------------------------------------------------------------

library(shiny)
library(mirt)
library(ggplot2)
library(DT)
library(shinythemes)
library(dplyr)
library(tibble)
library(tidyr)
library(psych)
library(polycor)

# ── 1. Constants --------------------------------------------------------------

FIT_LO  <- 0.7
FIT_HI  <- 1.3
COR_THRESHOLDS <- c(low = 0.2, moderate = 0.4)

MODEL_CHOICES <- c(
  "Partial Credit (Rasch)"           = "Rasch",
  "Generalized Partial Credit (GPCM)" = "gpcm",
  "Graded Response Model (GRM)"       = "graded"
)

COR_CHOICES <- c(
  "Corrected Item-Total" = "corrected",
  "Polyserial"           = "polyserial",
  "Pearson"              = "pearson"
)

# ── 2. Helper functions -------------------------------------------------------

#' Empirical reliability (proportion of observed variance that is true-score)
#'
#' @param theta  Numeric vector of ability estimates.
#' @param se     Numeric vector of standard errors.
#' @return Single numeric in [0, 1].
empirical_rxx <- function(theta, se) {
  var_error <- mean(se^2, na.rm = TRUE)
  var_obs   <- var(theta, na.rm = TRUE)
  if (is.na(var_obs) || var_obs <= 0) return(NA_real_)
  max(0, (var_obs - var_error) / var_obs)
}

#' Corrected item-total correlations via psych::alpha
#'
#' @param data  Numeric data frame of item responses.
#' @return Data frame with Item, r_drop, Mean, SD columns.
cor_corrected <- function(data) {
  res <- psych::alpha(data, check.keys = FALSE)
  res$item.stats |>
    as.data.frame() |>
    tibble::rownames_to_column("Item") |>
    select(Item, r_drop = r.drop, Mean = mean, SD = sd)
}

#' Polyserial item-total correlations
#'
#' @param data  Numeric data frame of item responses.
#' @return Data frame with Item, r_drop, Mean, SD columns.
cor_polyserial <- function(data) {
  totals <- rowSums(data, na.rm = TRUE)
  data.frame(
    Item   = names(data),
    r_drop = vapply(data, \(x) polycor::polyserial(x, totals - x), numeric(1)),
    Mean   = colMeans(data, na.rm = TRUE),
    SD     = apply(data, 2, sd, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}

#' Pearson item-total correlations (corrected for part-whole inflation)
#'
#' @param data  Numeric data frame of item responses.
#' @return Data frame with Item, r_drop, Mean, SD columns.
cor_pearson <- function(data) {
  totals <- rowSums(data, na.rm = TRUE)
  data.frame(
    Item   = names(data),
    r_drop = vapply(data, \(x) cor(x, totals - x, use = "pairwise.complete.obs"), numeric(1)),
    Mean   = colMeans(data, na.rm = TRUE),
    SD     = apply(data, 2, sd, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}

#' Dispatch item-total correlation calculation
#'
#' @param data      Numeric data frame of item responses.
#' @param cor_type  One of "corrected", "polyserial", "pearson".
#' @return Rounded data frame with Item, r_drop, Mean, SD.
calculate_item_stats <- function(data, cor_type) {
  fn <- switch(cor_type,
               corrected  = cor_corrected,
               polyserial = cor_polyserial,
               pearson    = cor_pearson,
               stop("Unknown cor_type: ", cor_type)
  )
  tryCatch(
    fn(data) |> mutate(across(where(is.numeric), \(x) round(x, 3))),
    error = \(e) data.frame(
      Item   = character(0), r_drop = numeric(0),
      Mean   = numeric(0),   SD     = numeric(0)
    )
  )
}

#' Inter-item correlation matrix
#'
#' @param data      Numeric data frame.
#' @param cor_type  One of "corrected", "polyserial", "pearson".
#' @return Square numeric matrix or NULL on failure.
calculate_cor_matrix <- function(data, cor_type) {
  tryCatch(
    if (cor_type == "polyserial") {
      polycor::hetcor(data, use = "pairwise.complete.obs")$correlations
    } else {
      cor(data, use = "pairwise.complete.obs")
    },
    error = \(e) NULL
  )
}

#' Tidy item fit statistics from a fitted mirt object
#'
#' Returns mirt's own infit/outfit MSQ columns directly — no recomputation.
#'
#' @param mod  A fitted mirt model.
#' @return Data frame with Item, S_X2, df.S_X2, RMSEA.S_X2, p.S_X2,
#'         infit.MSQ, outfit.MSQ (if available).
extract_fit_stats <- function(mod) {
  fit_raw <- mirt::itemfit(mod, fit_stats = "infit")
  
  # itemfit() column names can vary by mirt version; normalise defensively
  fit_df <- as.data.frame(fit_raw)
  
  # Rename the item identifier column to "Item" regardless of its original name
  id_col <- intersect(c("item", "Item"), names(fit_df))[1]
  if (!is.na(id_col) && id_col != "Item") {
    names(fit_df)[names(fit_df) == id_col] <- "Item"
  }
  
  # Ensure infit / outfit columns exist (mirt may name them infit.MSQ etc.)
  for (pair in list(c("infit",  c("infit.MSQ",  "Infit.MSQ",  "Infit")),
                    c("outfit", c("outfit.MSQ", "Outfit.MSQ", "Outfit")))) {
    canonical <- pair[[1]]
    candidates <- pair[[2]]
    if (!canonical %in% names(fit_df)) {
      found <- intersect(candidates, names(fit_df))[1]
      if (!is.na(found)) names(fit_df)[names(fit_df) == found] <- canonical
    }
  }
  
  fit_df |> mutate(across(where(is.numeric), \(x) round(x, 3)))
}

#' Identify threshold parameter columns from coef() output
#'
#' Matches b1, b2, … or d1, d2, … but NOT the discrimination column 'a'.
#'
#' @param col_names Character vector of column names.
#' @return Character vector of matched threshold column names.
threshold_cols <- function(col_names) {
  grep("^[bd][0-9]+$", col_names, value = TRUE)
}

#' Colour helper for item-total correlation bars
cor_fill_scale <- function() {
  scale_fill_gradient2(
    low = "#E24B4A", mid = "#EF9F27", high = "#639922",
    midpoint = COR_THRESHOLDS["moderate"],
    limits = c(-1, 1), guide = "none"
  )
}

# ── 3. UI ---------------------------------------------------------------------

ui <- fluidPage(
  theme = shinytheme("flatly"),
  tags$head(tags$style(HTML("
    .sidebar-section { margin-bottom: 16px; }
    .sidebar-section h5 { margin-bottom: 6px; font-weight: 600; }
    .note-box { background:#f8f9fa; border-left:3px solid #18bc9c;
                padding:8px 10px; font-size:12px; border-radius:2px; }
    .well { padding: 12px; }
  "))),
  
  titlePanel("Polytomous IRT Analysis"),
  
  sidebarLayout(
    sidebarPanel(
      width = 3,
      
      # — Data input
      div(class = "sidebar-section",
          h5("Data Input"),
          fileInput("file", NULL, accept = ".csv",
                    placeholder = "Upload CSV…"),
          checkboxInput("header", "First row is header", TRUE)
      ),
      
      # — Item selection
      div(class = "sidebar-section",
          h5("Item Selection"),
          div(style = "display:flex; gap:6px; margin-bottom:8px;",
              actionButton("select_all",   "All",  class = "btn-xs btn-default"),
              actionButton("deselect_all", "None", class = "btn-xs btn-default")
          ),
          uiOutput("item_selection_ui")
      ),
      
      hr(),
      
      # — Analysis settings
      div(class = "sidebar-section",
          h5("Model"),
          selectInput("model_type", NULL,
                      choices  = MODEL_CHOICES,
                      selected = "gpcm")
      ),
      
      div(class = "sidebar-section",
          h5("Item-Total Correlation"),
          selectInput("cor_type", NULL,
                      choices  = COR_CHOICES,
                      selected = "corrected")
      ),
      
      div(class = "sidebar-section",
          h5("ICC — Item Index"),
          uiOutput("icc_slider_ui")
      ),
      
      actionButton("analyze", "Run Analysis",
                   class = "btn-primary btn-block",
                   style = "margin-top:8px;"),
      
      hr(),
      
      div(class = "note-box",
          "Responses should be consecutive integers starting at 0 (e.g. 0, 1, 2).",
          "Each row = one respondent; each column = one item."
      )
    ),
    
    mainPanel(
      tabsetPanel(
        id = "main_tabs",
        
        tabPanel("Person Abilities",
                 h4("Ability Estimates"),
                 DTOutput("ability_table"),
                 hr(),
                 h4("Ability Distribution"),
                 plotOutput("ability_plot", height = "280px"),
                 hr(),
                 h4("Wright Map"),
                 p("Person ability distribution (bars) overlaid with item threshold locations (triangles).",
                   style = "color:#666; font-size:13px;"),
                 plotOutput("wright_map", height = "320px"),
                 hr(),
                 verbatimTextOutput("ability_stats")
        ),
        
        tabPanel("Item Parameters",
                 h4("IRT Parameter Estimates"),
                 DTOutput("item_table"),
                 hr(),
                 h4("Threshold Locations"),
                 plotOutput("threshold_plot", height = "350px"),
                 hr(),
                 h4("Discrimination Parameters"),
                 plotOutput("discrimination_plot", height = "300px")
        ),
        
        tabPanel("Item Diagnostics",
                 h4("Item-Total Correlations"),
                 DTOutput("item_total_table"),
                 hr(),
                 plotOutput("item_total_plot", height = "350px"),
                 div(style = "margin-top:12px;",
                     tags$ul(
                       tags$li(tags$b("r > 0.40:"), " Strong — retain"),
                       tags$li(tags$b("0.20 < r ≤ 0.40:"), " Moderate — review"),
                       tags$li(tags$b("r ≤ 0.20:"), " Weak — consider revision or removal")
                     )
                 ),
                 hr(),
                 h4("Inter-Item Correlation Matrix"),
                 plotOutput("correlation_matrix", height = "400px")
        ),
        
        tabPanel("Item Fit",
                 h4("Infit / Outfit Statistics"),
                 p("Acceptable range: 0.7 – 1.3 (highlighted green below).",
                   style = "color:#666; font-size:13px;"),
                 DTOutput("fit_table"),
                 hr(),
                 plotOutput("fit_plot", height = "350px")
        ),
        
        tabPanel("Item Characteristic Curves",
                 h4("Category Probability Curves"),
                 p("Each curve shows the probability of selecting a given response category across the latent trait.",
                   style = "color:#666; font-size:13px;"),
                 plotOutput("icc_plot", height = "420px")
        ),
        
        tabPanel("Model Diagnostics",
                 h4("Overall Model Fit (M2 Statistic)"),
                 verbatimTextOutput("model_fit"),
                 hr(),
                 h4("Reliability"),
                 verbatimTextOutput("reliability_output")
        )
      )
    )
  )
)

# ── 4. Server -----------------------------------------------------------------

server <- function(input, output, session) {
  
  # ── 4a. Reactive state ------------------------------------------------------
  
  rv <- reactiveValues(
    model        = NULL,
    ability      = NULL,
    item_params  = NULL,
    fit_stats    = NULL,
    m2_fit       = NULL,
    item_total   = NULL,
    cor_matrix   = NULL,
    reliability  = NULL,
    n_items      = 0L
  )
  
  # ── 4b. Data ingestion ------------------------------------------------------
  
  raw_data <- reactive({
    req(input$file)
    df <- read.csv(input$file$datapath, header = input$header,
                   stringsAsFactors = FALSE)
    
    # Coerce columns: keep numeric as-is, encode factors as integers
    df[] <- lapply(df, \(col) {
      if (is.numeric(col)) col else as.integer(as.factor(col))
    })
    
    complete <- df[complete.cases(df), , drop = FALSE]
    
    # Warn if any columns had suspicious coercion (all-NA after numeric parse)
    bad_cols <- names(df)[vapply(df, \(x) all(is.na(x)), logical(1))]
    if (length(bad_cols)) {
      showNotification(
        paste("Columns dropped (all NA after coercion):", paste(bad_cols, collapse = ", ")),
        type = "warning", duration = 8
      )
      complete <- complete[, !names(complete) %in% bad_cols, drop = FALSE]
    }
    
    validate(
      need(nrow(complete) >= 10, "Need at least 10 complete cases to proceed."),
      need(ncol(complete) >= 2,  "Need at least 2 item columns.")
    )
    
    complete
  })
  
  # ── 4c. Item selection UI ---------------------------------------------------
  
  output$item_selection_ui <- renderUI({
    req(raw_data())
    checkboxGroupInput("selected_items", NULL,
                       choices  = names(raw_data()),
                       selected = names(raw_data()))
  })
  
  observeEvent(input$select_all,   {
    req(raw_data())
    updateCheckboxGroupInput(session, "selected_items", selected = names(raw_data()))
  })
  
  observeEvent(input$deselect_all, {
    updateCheckboxGroupInput(session, "selected_items", selected = character(0))
  })
  
  # ── 4d. Analysis subset -----------------------------------------------------
  
  analysis_data <- reactive({
    req(raw_data(), input$selected_items, length(input$selected_items) >= 2)
    raw_data()[, input$selected_items, drop = FALSE]
  })
  
  # ── 4e. ICC slider (rendered post-analysis) ---------------------------------
  
  output$icc_slider_ui <- renderUI({
    n <- rv$n_items
    if (n < 1L) {
      return(p("Run analysis to enable.", style = "color:#999; font-size:12px;"))
    }
    item_names <- if (!is.null(rv$item_params)) rv$item_params$Item else as.character(seq_len(n))
    selectInput("icc_item", NULL,
                choices  = setNames(seq_len(n), item_names),
                selected = 1L)
  })
  
  # ── 4f. Main analysis -------------------------------------------------------
  
  observeEvent(input$analyze, {
    req(analysis_data())
    
    data <- analysis_data()   # bind once
    cor_type   <- input$cor_type
    model_type <- input$model_type
    
    # Disable button while running
    shinyjs_available <- requireNamespace("shinyjs", quietly = TRUE)
    
    notif_id <- showNotification(
      "Fitting IRT model — this may take a moment for large datasets…",
      duration = NULL, type = "message"
    )
    on.exit(removeNotification(notif_id), add = TRUE)
    
    tryCatch({
      
      # 1. Fit model -----------------------------------------------------------
      mod <- mirt::mirt(
        data      = data,
        model     = 1,
        itemtype  = model_type,
        SE        = TRUE,
        verbose   = FALSE
      )
      
      # 2. Ability estimates ---------------------------------------------------
      ability_raw <- mirt::fscores(mod, full.scores.SE = TRUE)
      ability_df  <- ability_raw |>
        as.data.frame() |>
        tibble::rownames_to_column("ID") |>
        mutate(across(where(is.numeric), \(x) round(x, 3)))
      
      # 3. Reliability ---------------------------------------------------------
      rel <- empirical_rxx(ability_df$F1, ability_df$SE_F1)
      
      # 4. Item parameters -----------------------------------------------------
      params_raw <- mirt::coef(mod, IRTpars = TRUE, simplify = TRUE)$items
      params_df  <- params_raw |>
        as.data.frame() |>
        tibble::rownames_to_column("Item") |>
        mutate(across(where(is.numeric), \(x) round(x, 3)))
      
      # 5. Fit statistics (infit/outfit from mirt directly) --------------------
      fit_df <- extract_fit_stats(mod)
      
      # 6. Overall model fit ---------------------------------------------------
      m2 <- tryCatch(mirt::M2(mod), error = \(e) NULL)
      
      # 7. Item-total correlations ---------------------------------------------
      item_total_df <- calculate_item_stats(data, cor_type)
      
      # 8. Inter-item correlation matrix ---------------------------------------
      cor_mat <- calculate_cor_matrix(data, cor_type)
      
      # ── Commit all results atomically ----------------------------------------
      rv$model       <- mod
      rv$ability     <- ability_df
      rv$item_params <- params_df
      rv$fit_stats   <- fit_df
      rv$m2_fit      <- m2
      rv$item_total  <- item_total_df
      rv$cor_matrix  <- cor_mat
      rv$reliability <- rel
      rv$n_items     <- ncol(data)
      
      showNotification("Analysis complete.", type = "message", duration = 3)
      
    }, error = \(e) {
      showNotification(paste("Analysis failed:", conditionMessage(e)),
                       type = "error", duration = 10)
    })
  })
  
  # ── 5. Outputs --------------------------------------------------------------
  
  # ── 5a. Person abilities ----------------------------------------------------
  
  output$ability_table <- renderDT({
    req(rv$ability)
    datatable(rv$ability,
              rownames = FALSE,
              options  = list(pageLength = 10, scrollX = TRUE))
  })
  
  output$ability_plot <- renderPlot({
    req(rv$ability)
    ggplot(rv$ability, aes(x = F1)) +
      geom_histogram(fill = "#18bc9c", color = "white", bins = 30) +
      labs(title = "Distribution of Ability Estimates",
           x = "Ability (\u03b8)", y = "Count") +
      theme_minimal(base_size = 13)
  })
  
  output$wright_map <- renderPlot({
    req(rv$item_params, rv$ability)
    
    tcols <- threshold_cols(names(rv$item_params))
    
    if (length(tcols) == 0L) {
      return(ggplot() +
               annotate("text", x = 0.5, y = 0.5,
                        label = "No threshold parameters found in this model.") +
               theme_void())
    }
    
    thresholds <- rv$item_params |>
      select(Item, all_of(tcols)) |>
      pivot_longer(-Item, names_to = "Threshold", values_to = "Value") |>
      filter(!is.na(Value))
    
    ggplot() +
      geom_histogram(data = rv$ability, aes(x = F1),
                     fill = "#3498db", color = "white",
                     bins = 30, alpha = 0.45) +
      geom_point(data = thresholds,
                 aes(x = Value, y = 0, color = Item),
                 shape = 17, size = 3.5, alpha = 0.85) +
      labs(title = "Wright Map: Person Abilities vs. Item Thresholds",
           x = "Latent Trait (\u03b8)", y = "Frequency",
           color = "Item") +
      theme_minimal(base_size = 13) +
      theme(legend.position = "right")
  })
  
  output$ability_stats <- renderPrint({
    req(rv$ability, rv$reliability)
    cat("── Ability Score Summary ────────────────\n\n")
    print(summary(rv$ability$F1))
    cat("\n── Empirical Reliability ───────────────\n\n")
    cat(sprintf("Rxx = %.3f\n", rv$reliability))
    cat("\nBenchmarks: \u22650.90 Excellent | 0.80\u20130.89 Good",
        "| 0.70\u20130.79 Acceptable | <0.70 Marginal\n")
  })
  
  # ── 5b. Item parameters -----------------------------------------------------
  
  output$item_table <- renderDT({
    req(rv$item_params)
    datatable(rv$item_params,
              rownames = FALSE,
              options  = list(pageLength = 15, scrollX = TRUE))
  })
  
  output$threshold_plot <- renderPlot({
    req(rv$item_params)
    
    tcols <- threshold_cols(names(rv$item_params))
    if (length(tcols) == 0L) {
      return(ggplot() +
               annotate("text", x = 0.5, y = 0.5,
                        label = "No threshold parameters available.") +
               theme_void())
    }
    
    tdata <- rv$item_params |>
      select(Item, all_of(tcols)) |>
      pivot_longer(-Item, names_to = "Threshold", values_to = "Value") |>
      filter(!is.na(Value))
    
    ggplot(tdata, aes(x = reorder(Item, Value, median),
                      y = Value, color = Threshold)) +
      geom_point(size = 3) +
      geom_line(aes(group = Item), alpha = 0.4, linewidth = 0.7) +
      coord_flip() +
      labs(title = "Item Threshold Parameters",
           x = "Item", y = "Threshold Location (\u03b8)") +
      theme_minimal(base_size = 13) +
      theme(legend.position = "top")
  })
  
  output$discrimination_plot <- renderPlot({
    req(rv$item_params)
    
    if (!"a" %in% names(rv$item_params)) {
      return(ggplot() +
               annotate("text", x = 0.5, y = 0.5,
                        label = "Discrimination (a) not available for this model.") +
               theme_void())
    }
    
    ggplot(rv$item_params, aes(x = reorder(Item, a), y = a)) +
      geom_col(fill = "#2c3e50", width = 0.65) +
      coord_flip() +
      labs(title = "Item Discrimination Parameters",
           x = "Item", y = "Discrimination (a)") +
      theme_minimal(base_size = 13)
  })
  
  # ── 5c. Item diagnostics ----------------------------------------------------
  
  output$item_total_table <- renderDT({
    req(rv$item_total)
    validate(need(nrow(rv$item_total) > 0, "Correlation calculation returned no results."))
    
    display <- rv$item_total |>
      rename("Item-Total r" = r_drop, "Mean" = Mean, "SD" = SD)
    
    datatable(display,
              rownames = FALSE,
              options  = list(pageLength = 15, scrollX = TRUE)) |>
      formatStyle(
        "Item-Total r",
        backgroundColor = styleInterval(
          c(COR_THRESHOLDS["low"], COR_THRESHOLDS["moderate"]),
          c("#FCEBEB", "#FAEEDA", "#EAF3DE")
        )
      )
  })
  
  output$item_total_plot <- renderPlot({
    req(rv$item_total)
    validate(need(nrow(rv$item_total) > 0, "No correlation data to plot."))
    
    cor_label <- switch(input$cor_type,
                        corrected  = "Corrected Item-Total",
                        polyserial = "Polyserial Item-Total",
                        pearson    = "Pearson Item-Total"
    )
    
    ggplot(rv$item_total,
           aes(x = reorder(Item, r_drop), y = r_drop, fill = r_drop)) +
      geom_col(width = 0.7) +
      geom_hline(yintercept = COR_THRESHOLDS["low"],
                 linetype = "dashed", color = "#E24B4A", linewidth = 0.6) +
      geom_hline(yintercept = COR_THRESHOLDS["moderate"],
                 linetype = "dashed", color = "#3B6D11", linewidth = 0.6) +
      cor_fill_scale() +
      coord_flip() +
      labs(title = paste(cor_label, "Correlation"),
           x = "Item", y = "r") +
      theme_minimal(base_size = 13)
  })
  
  output$correlation_matrix <- renderPlot({
    req(rv$cor_matrix)
    
    mat <- rv$cor_matrix
    n   <- nrow(mat)
    
    # Scale axis text to remain legible with many items
    axis_size <- max(6, min(11, 120 / n))
    
    as.data.frame(as.table(mat)) |>
      rename(Item1 = Var1, Item2 = Var2, Correlation = Freq) |>
      ggplot(aes(x = Item1, y = Item2, fill = Correlation)) +
      geom_tile(color = "white", linewidth = 0.3) +
      scale_fill_gradient2(low = "#E24B4A", mid = "white", high = "#185FA5",
                           midpoint = 0, limits = c(-1, 1)) +
      labs(x = NULL, y = NULL, title = "Inter-Item Correlation Matrix") +
      theme_minimal(base_size = 12) +
      theme(
        axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1,
                                   size = axis_size),
        axis.text.y = element_text(size = axis_size)
      )
  })
  
  # ── 5d. Item fit -------------------------------------------------------------
  
  output$fit_table <- renderDT({
    req(rv$fit_stats)
    
    dt <- datatable(rv$fit_stats,
                    rownames = FALSE,
                    options  = list(pageLength = 15, scrollX = TRUE))
    
    # Apply colour coding only if infit / outfit columns exist
    if ("infit" %in% names(rv$fit_stats)) {
      dt <- dt |> formatStyle(
        "infit",
        backgroundColor = styleInterval(
          c(FIT_LO, FIT_HI),
          c("#FCEBEB", "#EAF3DE", "#FCEBEB")
        )
      )
    }
    if ("outfit" %in% names(rv$fit_stats)) {
      dt <- dt |> formatStyle(
        "outfit",
        backgroundColor = styleInterval(
          c(FIT_LO, FIT_HI),
          c("#FCEBEB", "#EAF3DE", "#FCEBEB")
        )
      )
    }
    dt
  })
  
  output$fit_plot <- renderPlot({
    req(rv$fit_stats)
    
    fit_cols <- intersect(c("infit", "outfit"), names(rv$fit_stats))
    validate(need(length(fit_cols) > 0,
                  "No infit/outfit columns found in fit statistics."))
    
    id_col <- if ("Item" %in% names(rv$fit_stats)) "Item" else names(rv$fit_stats)[1]
    
    rv$fit_stats |>
      select(all_of(c(id_col, fit_cols))) |>
      pivot_longer(-all_of(id_col), names_to = "Statistic", values_to = "Value") |>
      rename(Item = all_of(id_col)) |>
      ggplot(aes(x = reorder(Item, Value), y = Value, color = Statistic)) +
      geom_point(size = 3) +
      geom_hline(yintercept = c(FIT_LO, FIT_HI),
                 linetype = "dashed", color = "#E24B4A", linewidth = 0.5) +
      coord_flip() +
      labs(title = "Infit and Outfit MSQ",
           x = "Item", y = "Fit Value",
           caption = sprintf("Dashed lines mark acceptable range [%.1f, %.1f]",
                             FIT_LO, FIT_HI)) +
      theme_minimal(base_size = 13) +
      theme(legend.position = "top")
  })
  
  # ── 5e. Item Characteristic Curves ------------------------------------------
  
  output$icc_plot <- renderPlot({
    req(rv$model, input$icc_item)
    
    item_idx <- as.integer(input$icc_item)
    validate(
      need(!is.na(item_idx), "Select a valid item."),
      need(item_idx >= 1L && item_idx <= rv$n_items,
           sprintf("Item index out of range (1 – %d).", rv$n_items))
    )
    
    tryCatch(
      mirt::itemplot(rv$model, item = item_idx, type = "trace"),
      error = \(e) {
        ggplot() +
          annotate("text", x = 0.5, y = 0.5,
                   label = paste("Could not plot item:", conditionMessage(e))) +
          theme_void()
      }
    )
  })
  
  # ── 5f. Model diagnostics ---------------------------------------------------
  
  output$model_fit <- renderPrint({
    req(rv$model)
    cat("── M2 Model Fit ─────────────────────────\n\n")
    if (!is.null(rv$m2_fit)) {
      print(rv$m2_fit)
    } else {
      cat("M2 statistic could not be computed for this model/data combination.\n")
    }
    cat("\n── Item-Level Fit Summary ───────────────\n\n")
    if (!is.null(rv$fit_stats)) print(rv$fit_stats) else cat("Not available.\n")
  })
  
  output$reliability_output <- renderPrint({
    req(rv$reliability)
    rxx <- rv$reliability
    cat(sprintf("Empirical Reliability (Rxx): %.3f\n\n", rxx))
    cat("Interpretation:\n")
    cat(sprintf("  %s\n", dplyr::case_when(
      rxx >= 0.90 ~ "\u2265 0.90  Excellent",
      rxx >= 0.80 ~ "0.80 \u2013 0.89  Good",
      rxx >= 0.70 ~ "0.70 \u2013 0.79  Acceptable",
      TRUE        ~ "< 0.70  Marginal \u2014 consider revising items"
    )))
    cat("\nNote: Rxx = (Var_theta - Mean_SE\u00b2) / Var_theta\n")
  })
}

# ── 6. Launch -----------------------------------------------------------------

shinyApp(ui = ui, server = server)