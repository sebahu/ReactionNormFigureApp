# =============================================================================
#  Reaction Norm Explorer  -  R Shiny app
#
#  Data: one trait, indexed by genotype, environment (one factor/gradient that
#  varies) and replicate.  Long format, one row per measurement.
#
#  Install once:
#    install.packages(c("shiny", "ggplot2", "lme4", "lmerTest", "car"))
#  Run:
#    shiny::runApp("reaction_norm_app")
# =============================================================================

required <- c("shiny", "ggplot2", "lme4", "lmerTest", "car")
missing_pkgs <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) {
  stop("Please install: install.packages(c(",
       paste0('"', missing_pkgs, '"', collapse = ", "), "))")
}
library(shiny)
library(ggplot2)
library(splines)   # ns() for the spline reaction norm

# ---------------------------------------------------------------- helpers ----

simulate_example <- function(seed = 1) {
  set.seed(seed)
  G <- sprintf("G%02d", 1:8)
  E <- c(15, 20, 25, 30, 35)
  d <- expand.grid(genotype = G, temperature = E, replicate = 1:4,
                   stringsAsFactors = FALSE)
  g_int   <- rnorm(8, 50, 5)
  g_slope <- rnorm(8, 0.8, 0.5)
  g_curv  <- rnorm(8, -0.02, 0.015)
  i <- match(d$genotype, G)
  x <- d$temperature - 25
  d$trait <- round(g_int[i] + g_slope[i] * x + g_curv[i] * x^2 +
                     rnorm(nrow(d), 0, 2.5), 2)
  d
}

guess_col <- function(nms, pattern, default) {
  i <- grep(pattern, nms, ignore.case = TRUE)
  if (length(i)) nms[i[1]] else nms[min(default, length(nms))]
}

# format an anova-like object as a data.frame for display
tidy_tab <- function(x) {
  df <- as.data.frame(x)
  df <- cbind(Term = rownames(df), df, stringsAsFactors = FALSE)
  rownames(df) <- NULL
  for (n in names(df)) {
    if (is.numeric(df[[n]])) {
      df[[n]] <- if (grepl("^Pr|p\\.value|p-value", n)) {
        format.pval(df[[n]], digits = 3, eps = 1e-4)
      } else {
        signif(df[[n]], 4)
      }
    }
  }
  df
}

model_choices <- c(
  "Genotype means (connect environment means)" = "means",
  "Linear regression per genotype"             = "linear",
  "Quadratic polynomial per genotype"          = "quad",
  "Natural cubic spline per genotype"          = "spline",
  "Finlay-Wilkinson (regression on env. index)" = "fw"
)

# ------------------------------------------------------------------- UI -----

ui <- fluidPage(
  titlePanel("Reaction Norm Explorer"),
  sidebarLayout(
    sidebarPanel(
      width = 4,
      
      h4("1. Data"),
      checkboxInput("use_example", "Use simulated example data", TRUE),
      fileInput("file", "Or upload a CSV file (long format)", accept = c(".csv", ".txt")),
      radioButtons("sep", "Separator", c("Comma" = ",", "Semicolon" = ";", "Tab" = "\t"),
                   inline = TRUE),
      uiOutput("map_ui"),
      checkboxInput("env_numeric", "Environment is a quantitative variable", TRUE),
      
      hr(),
      h4("2. Elements of the graph"),
      checkboxInput("show_reps",  "Individual replicates", TRUE),
      checkboxInput("show_means", "Genotype means per environment (\u00b1 SE)", TRUE),
      conditionalPanel("input.show_means",
                       checkboxInput("show_se", "Draw SE bars", TRUE),
                       checkboxInput("show_mean_line", "Connect means (dotted line)", FALSE)),
      checkboxInput("show_rn", "Calculated reaction norm", TRUE),
      
      conditionalPanel("input.show_rn",
                       selectInput("model", "Model used for the reaction norm", model_choices),
                       conditionalPanel("input.model == 'spline'",
                                        sliderInput("spline_df", "Spline degrees of freedom", 2, 6, 3, step = 1)),
                       checkboxInput("show_ci", "Confidence band (fixed-effects fit only)", FALSE),
                       conditionalPanel("input.show_ci",
                                        sliderInput("ci_level", "Confidence level", 0.80, 0.99, 0.95, step = 0.01))
      ),
      
      hr(),
      h4("3. Genotype \u00d7 environment effect"),
      radioButtons("gxe", NULL,
                   c("Fixed  (lm: trait ~ G * E)"               = "fixed",
                     "Random (lmer: genotype & G\u00d7E random)" = "random")),
      conditionalPanel("input.gxe == 'fixed'",
                       radioButtons("aov_type", "Sums of squares", c("I", "II", "III"),
                                    selected = "II", inline = TRUE)),
      helpText("Fixed: the genotypes are the specific entities of interest; each ",
               "reaction norm is estimated independently. Random: genotypes are a ",
               "sample from a population; reaction norms are BLUPs shrunk toward ",
               "the population mean."),
      
      hr(),
      h4("4. Display"),
      uiOutput("geno_ui"),
      checkboxInput("facet", "One panel per genotype", FALSE),
      checkboxInput("legend", "Show legend", TRUE),
      sliderInput("jitter", "Horizontal jitter of replicates", 0, 0.05, 0.01, step = 0.005),
      downloadButton("dl_plot", "Download plot (PNG)")
    ),
    
    mainPanel(
      width = 8,
      tabsetPanel(
        tabPanel("Reaction norms", br(), plotOutput("plot", height = "560px")),
        tabPanel("ANOVA", br(), uiOutput("aov_ui")),
        tabPanel("Model details", br(),
                 verbatimTextOutput("model_formula"),
                 verbatimTextOutput("model_summary")),
        tabPanel("Data", br(), tableOutput("data_head"))
      )
    )
  )
)

# --------------------------------------------------------------- server -----

server <- function(input, output, session) {
  
  # ---- raw data --------------------------------------------------------
  observeEvent(input$file, updateCheckboxInput(session, "use_example", value = FALSE))
  
  raw <- reactive({
    if (isTRUE(input$use_example) || is.null(input$file)) {
      simulate_example()
    } else {
      read.csv(input$file$datapath, sep = input$sep, stringsAsFactors = FALSE)
    }
  })
  
  output$map_ui <- renderUI({
    nms <- names(raw())
    tagList(
      selectInput("col_g", "Genotype column",    nms, guess_col(nms, "gen|line|acc|strain|clone", 1)),
      selectInput("col_e", "Environment column", nms, guess_col(nms, "env|temp|treat|cond|dose|light", 2)),
      selectInput("col_r", "Replicate column",   nms, guess_col(nms, "rep", 3)),
      selectInput("col_y", "Trait column",       nms, guess_col(nms, "trait|pheno|value|resp|^y$", 4))
    )
  })
  
  observeEvent(input$col_e, {
    updateCheckboxInput(session, "env_numeric", value = is.numeric(raw()[[input$col_e]]))
  })
  
  # ---- standardised data ----------------------------------------------
  # G = genotype factor, E = numeric environment position, Ef = environment factor
  dat <- reactive({
    req(input$col_g, input$col_e, input$col_r, input$col_y)
    cols <- c(input$col_g, input$col_e, input$col_r, input$col_y)
    validate(need(!anyDuplicated(cols), "Please map four different columns."))
    r <- raw()
    d <- data.frame(G = as.character(r[[input$col_g]]),
                    E_raw = r[[input$col_e]],
                    R = r[[input$col_r]],
                    y = suppressWarnings(as.numeric(r[[input$col_y]])),
                    stringsAsFactors = FALSE)
    d <- d[complete.cases(d), ]
    validate(need(nrow(d) > 0, "No complete rows. Is the trait column numeric?"))
    
    labels <- NULL
    if (isTRUE(input$env_numeric)) {
      E <- suppressWarnings(as.numeric(d$E_raw))
      validate(need(!anyNA(E), "Environment column is not numeric: untick the quantitative option."))
      d$E <- E
    } else {
      lv <- if (is.numeric(d$E_raw)) sort(unique(d$E_raw)) else sort(unique(as.character(d$E_raw)))
      d$E <- match(d$E_raw, lv)
      labels <- as.character(lv)
    }
    d$G  <- factor(d$G, levels = unique(d$G))
    d$Ef <- factor(d$E, levels = sort(unique(d$E)))
    attr(d, "env_labels") <- labels
    d
  })
  
  output$geno_ui <- renderUI({
    lv <- levels(dat()$G)
    selectizeInput("genos", "Genotypes shown", lv, selected = lv, multiple = TRUE)
  })
  
  # ---- model fitting ---------------------------------------------------
  mod <- reactive({
    d <- dat(); m <- input$model; gxe <- input$gxe
    nG <- nlevels(d$G); nE <- nlevels(d$Ef)
    validate(
      need(nG >= 2, "Need at least two genotypes."),
      need(nE >= 2, "Need at least two environments."),
      need(isTRUE(input$env_numeric) || m == "means",
           "Regression-type models need a quantitative environment. Choose 'Genotype means' or tick the quantitative option."),
      need(!(gxe == "random" && m == "fw"),
           "Finlay-Wilkinson is only available with fixed G\u00d7E."),
      need(nE >= switch(m, means = 2, linear = 2, quad = 3, spline = input$spline_df + 1, fw = 2),
           "Too few environments for this model.")
    )
    
    if (m == "fw") d$Eidx <- ave(d$y, d$E) - mean(d$y)    # environmental index
    
    term <- switch(m,
                   means  = "Ef",
                   linear = "E",
                   quad   = "poly(E, 2)",
                   spline = sprintf("ns(E, df = %d)", input$spline_df),
                   fw     = NA_character_)
    
    # build the model formula as a string first
    if (gxe == "fixed") {
      if (m == "fw") {
        fml_txt <- "y ~ G + G:Eidx"
      } else {
        fml_txt <- paste("y ~ G *", term)
      }
    } else {
      if (m == "means") {
        fml_txt <- "y ~ Ef + (1 | G) + (1 | G:Ef)"
      } else {
        fml_txt <- sprintf("y ~ %s + (1 + %s | G)", term, term)
      }
    }
    fml <- as.formula(fml_txt)
    
    contr <- NULL
    if (gxe == "fixed" && input$aov_type == "III") {
      contr <- list(G = "contr.sum", Ef = "contr.sum")
    }
    
    fit <- tryCatch({
      if (gxe == "fixed") {
        suppressWarnings(lm(fml, data = d, contrasts = contr))
      } else {
        lmerTest::lmer(fml, data = d, REML = TRUE)
      }
    }, error = function(e) e)
    
    if (inherits(fit, "error")) {
      validate(need(FALSE, paste("Model could not be fitted:", conditionMessage(fit))))
    }
    if (gxe == "fixed") {
      validate(need(df.residual(fit) > 0,
                    "No residual degrees of freedom - this model needs replicates beyond the number of parameters."))
    }
    list(fit = fit, d = d, m = m, gxe = gxe)
  })
  
  # ---- predictions (fitted reaction norms) -----------------------------
  preds <- reactive({
    mm <- mod(); d <- mm$d; fit <- mm$fit; m <- mm$m
    envs <- sort(unique(d$E))
    Eseq <- if (m %in% c("means", "fw") || !isTRUE(input$env_numeric)) {
      envs
    } else {
      seq(min(envs), max(envs), length.out = 100)
    }
    grid <- expand.grid(G = levels(d$G), E = Eseq, stringsAsFactors = FALSE)
    grid$G  <- factor(grid$G, levels = levels(d$G))
    grid$Ef <- factor(grid$E, levels = envs)
    if (m == "fw") {
      idx <- unique(data.frame(E = d$E, Eidx = d$Eidx)); idx <- idx[order(idx$E), ]
      grid$Eidx <- approx(idx$E, idx$Eidx, xout = grid$E, rule = 2)$y
    }
    if (mm$gxe == "fixed") {
      p <- suppressWarnings(predict(fit, grid, se.fit = TRUE))
      grid$fit <- p$fit
      tc <- qt(1 - (1 - input$ci_level) / 2, p$df)
      grid$lwr <- p$fit - tc * p$se.fit
      grid$upr <- p$fit + tc * p$se.fit
    } else {
      grid$fit <- as.numeric(predict(fit, grid, re.form = NULL))
    }
    grid
  })
  
  # ---- plot ------------------------------------------------------------
  plot_obj <- reactive({
    d <- dat(); req(input$genos)
    d <- d[d$G %in% input$genos, ]
    validate(need(nrow(d) > 0, "No genotype selected."))
    xr <- diff(range(d$E)); if (xr == 0) xr <- 1
    
    p <- ggplot(mapping = aes(x = E, colour = G, fill = G))
    
    if (input$show_rn) {
      pr <- preds(); pr <- pr[pr$G %in% input$genos, ]
      if (input$show_ci && "lwr" %in% names(pr) && input$gxe == "fixed") {
        p <- p + geom_ribbon(data = pr, aes(ymin = lwr, ymax = upr), alpha = 0.15, colour = NA)
      }
      p <- p + geom_line(data = pr, aes(y = fit), linewidth = 1)
    }
    if (input$show_reps) {
      p <- p + geom_point(data = d, aes(y = y), alpha = 0.5, size = 1.8,
                          position = position_jitter(width = input$jitter * xr, height = 0, seed = 1))
    }
    if (input$show_means) {
      mn <- do.call(data.frame, aggregate(y ~ G + E, data = d,
                                          FUN = function(v) c(mean = mean(v), se = sd(v) / sqrt(length(v)))))
      if (input$show_mean_line) {
        p <- p + geom_line(data = mn, aes(y = y.mean), linetype = "dotted")
      }
      if (input$show_se) {
        p <- p + geom_errorbar(data = mn, aes(ymin = y.mean - y.se, ymax = y.mean + y.se),
                               width = 0.02 * xr)
      }
      p <- p + geom_point(data = mn, aes(y = y.mean), size = 3.5, shape = 21, colour = "black")
    }
    
    labs_env <- attr(dat(), "env_labels")
    if (!is.null(labs_env)) {
      p <- p + scale_x_continuous(breaks = seq_along(labs_env), labels = labs_env)
    }
    p <- p + labs(x = input$col_e, y = input$col_y, colour = "Genotype", fill = "Genotype") +
      theme_bw(base_size = 14)
    if (input$facet) p <- p + facet_wrap(~G)
    if (!input$legend || input$facet) p <- p + theme(legend.position = "none")
    p
  })
  
  output$plot <- renderPlot(plot_obj(), res = 110)
  
  output$dl_plot <- downloadHandler(
    filename = function() "reaction_norms.png",
    content  = function(file) ggsave(file, plot_obj(), width = 9, height = 6.5, dpi = 300)
  )
  
  # ---- ANOVA -----------------------------------------------------------
  output$aov_ui <- renderUI({
    if (input$gxe == "fixed") {
      tagList(
        h4("Fixed-effects ANOVA"),
        p("Model: ", code("trait ~ Genotype * Environment-term"),
          ". A significant interaction row means the reaction norms are not parallel (G\u00d7E)."),
        tableOutput("aov_fixed")
      )
    } else {
      tagList(
        h4("Fixed effects (Satterthwaite F-tests)"),
        tableOutput("aov_mixed_fixed"),
        h4("Random effects (likelihood-ratio tests)"),
        p("Each row shows the fit after dropping that term; a small p-value means the term is needed."),
        tableOutput("aov_mixed_random"),
        h4("Variance components"),
        tableOutput("aov_vc")
      )
    }
  })
  
  output$aov_fixed <- renderTable({
    mm <- mod(); req(mm$gxe == "fixed")
    tab <- tryCatch(
      if (input$aov_type == "I") stats::anova(mm$fit) else car::Anova(mm$fit, type = input$aov_type),
      error = function(e) NULL)
    validate(need(!is.null(tab), "ANOVA could not be computed for this model/type."))
    tidy_tab(tab)
  }, digits = 4, na = "")
  
  output$aov_mixed_fixed <- renderTable({
    mm <- mod(); req(mm$gxe == "random")
    tidy_tab(anova(mm$fit))
  }, digits = 4, na = "")
  
  output$aov_mixed_random <- renderTable({
    mm <- mod(); req(mm$gxe == "random")
    tidy_tab(lmerTest::ranova(mm$fit))
  }, digits = 4, na = "")
  
  output$aov_vc <- renderTable({
    mm <- mod(); req(mm$gxe == "random")
    vc <- as.data.frame(lme4::VarCorr(mm$fit))
    vc$pct_of_variance <- ifelse(is.na(vc$var2), 100 * vc$vcov / sum(vc$vcov[is.na(vc$var2)]), NA)
    vc[, c("grp", "var1", "var2", "vcov", "sdcor", "pct_of_variance")]
  }, digits = 4, na = "")
  
  # ---- model details / data -------------------------------------------
  output$model_formula <- renderPrint({
    mm <- mod()
    cat("G\u00d7E treated as:", mm$gxe, "\n")
    cat("Reaction norm model:", names(model_choices)[model_choices == mm$m], "\n")
    cat("Formula: "); print(formula(mm$fit))
  })
  output$model_summary <- renderPrint(summary(mod()$fit))
  output$data_head <- renderTable(head(raw(), 50))
}

shinyApp(ui, server)