# =============================================================================
#  Reaction Norm Explorer  -  R Shiny app
#
#  Data: one trait, indexed by genotype, environment (one factor/gradient that
#  varies) and replicate.  Long format, one row per measurement.
#
#  Install once:
#    install.packages(c("shiny", "ggplot2", "lme4", "lmerTest", "car"))
#    install.packages("systemfonts")   # optional: lists the installed fonts
#  Run:
#    shiny::runApp("reaction_norm_app")
#
#  All settings live on the "Setup" tab. They are applied (and everything is
#  recomputed) when you switch from "Setup" to any other tab.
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

`%||%` <- function(a, b) if (is.null(a)) b else a

UNIT_DEFAULT <- "Fill in unit"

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

# Preselect columns: exact known names first, then fall back to name patterns
pick_cols <- function(nms) {
  low <- tolower(nms)
  find <- function(x) {
    i <- match(tolower(x), low)
    if (is.na(i)) NULL else nms[i]
  }
  g <- find("biologicalMaterialId") %||% guess_col(nms, "gen|line|acc|strain|clone", 1)
  e <- find("temperatureDay")       %||% guess_col(nms, "env|temp|treat|cond|dose|light", 2)
  r <- find("sampleId")             %||% guess_col(nms, "rep", 3)
  tn <- match("temperaturenight", low)
  y <- if (!is.na(tn) && tn < length(nms)) {
    nms[tn + 1]                      # the column right after temperatureNight
  } else {
    guess_col(nms, "trait|pheno|value|resp|^y$", 4)
  }
  list(g = g, e = e, r = r, y = y)
}

# Default label/unit for the environment (x) axis, depending on the column
env_defaults <- function(col) {
  if (identical(tolower(col), "temperatureday")) {
    list(label = "day temperature", unit = "\u00b0C")
  } else {
    list(label = col, unit = UNIT_DEFAULT)
  }
}

axis_label <- function(lab, unit, fallback) {
  lab <- if (is.null(lab) || !nzchar(trimws(lab))) fallback else trimws(lab)
  if (is.null(unit) || !nzchar(trimws(unit)) || trimws(unit) == UNIT_DEFAULT) {
    lab
  } else {
    paste0(lab, " [", trimws(unit), "]")
  }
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
  "Genotype means (connect environment means)"  = "means",
  "Linear regression per genotype"              = "linear",
  "Quadratic polynomial per genotype"           = "quad",
  "Natural cubic spline per genotype"           = "spline",
  "Finlay-Wilkinson (regression on env. index)" = "fw"
)

bar_choices <- c(
  "None"                               = "none",
  "Standard error (mean \u00b1 SE)"    = "se",
  "25th \u2013 75th percentile"        = "25",
  "20th \u2013 80th percentile"        = "20",
  "15th \u2013 85th percentile"        = "15",
  "10th \u2013 90th percentile"        = "10",
  "5th \u2013 95th percentile"         = "5"
)

format_choices <- c("PNG" = "png", "PDF" = "pdf", "SVG" = "svg",
                    "TIFF" = "tiff", "JPEG" = "jpeg", "EPS" = "eps")

# ---- fonts ------------------------------------------------------------------
# System fonts are listed with the 'systemfonts' package (optional but
# recommended: install.packages("systemfonts")). Without it only the generic
# families are offered.
available_fonts <- function() {
  fams <- character(0)
  if (requireNamespace("systemfonts", quietly = TRUE)) {
    fams <- tryCatch(sort(unique(systemfonts::system_fonts()$family)),
                     error = function(e) character(0))
  }
  unique(c("sans", "serif", "mono", fams))
}

# Arial if available; otherwise a metric-compatible / similar sans font
default_font <- function(fonts) {
  for (f in c("Arial", "Helvetica", "Liberation Sans")) {
    if (f %in% fonts) return(f)
  }
  "sans"
}

# Graphics device for each export format (cairo devices embed system fonts)
device_for <- function(fmt) {
  cairo <- isTRUE(capabilities("cairo"))
  switch(fmt,
         pdf = if (cairo) grDevices::cairo_pdf else "pdf",
         eps = if (cairo) grDevices::cairo_ps  else "eps",
         svg = grDevices::svg,
         fmt)
}

# ---- resizable preview frame (CSS + JavaScript) ----------------------------
plot_frame_css <- r"---(
#plot_frame {
  width: 640px; height: 462px;
  min-width: 160px; min-height: 120px;
  max-width: 70vw; max-height: 70vh;      /* never more than 70 % of the window */
  resize: both; overflow: hidden;         /* drag the lower-right corner */
  outline: 1px dashed #999; background: #fff;
}
#plot_frame .shiny-image-output, #plot_frame img {
  width: 100% !important; height: 100% !important; display: block;
}
)---"

plot_frame_js <- r"---(
(function () {
  var frame = document.getElementById("plot_frame");
  if (!frame) return;
  var timer = null;

  function limits() { return { w: 0.7 * window.innerWidth, h: 0.7 * window.innerHeight }; }

  function send() {
    var w = frame.clientWidth, h = frame.clientHeight;
    if (w <= 0 || h <= 0) return;                     // tab not visible
    if (!(window.Shiny && Shiny.setInputValue)) { schedule(); return; }
    Shiny.setInputValue("frame_dim", { w: w, h: h }, { priority: "event" });
  }
  function schedule() { clearTimeout(timer); timer = setTimeout(send, 250); }

  function styleSize() {
    return { w: parseFloat(frame.style.width)  || 640,
             h: parseFloat(frame.style.height) || 462 };
  }
  // keep the width, change the height to the new aspect ratio (w / h),
  // and respect the 70 % limit
  function applyRatio(r) {
    var s = styleSize(), L = limits();
    var w = Math.max(160, Math.min(s.w, L.w, L.h * r));
    frame.style.width  = Math.round(w) + "px";
    frame.style.height = Math.round(w / r) + "px";
  }

  new ResizeObserver(schedule).observe(frame);

  function register() {
    if (window.Shiny && Shiny.addCustomMessageHandler) {
      Shiny.addCustomMessageHandler("set_ratio", function (msg) {
        if (msg.maximize) {
          // size fields were edited: use the largest frame (<= 70 % of the
          // window in both directions) with the new proportions
          var L = limits();
          var w = Math.max(160, Math.min(L.w, L.h * msg.ratio));
          frame.style.width  = Math.round(w) + "px";
          frame.style.height = Math.round(w / msg.ratio) + "px";
          return;
        }
        var s = styleSize();
        if (Math.abs((s.w / s.h) / msg.ratio - 1) < 0.003) return;
        applyRatio(msg.ratio);
      });
    } else {
      setTimeout(register, 100);
    }
  }
  register();

  window.addEventListener("resize", function () {
    var s = styleSize(); applyRatio(s.w / s.h);
  });
})();
)---"

fonts_available <- available_fonts()

# ------------------------------------------------------------------- UI -----

ui <- fluidPage(
  tags$head(tags$style(HTML(plot_frame_css))),
  titlePanel("Reaction Norm Explorer"),
  tabsetPanel(
    id = "tabs", selected = "Setup",
    
    # ------------------------------------------------------------- Setup ----
    tabPanel("Setup", value = "Setup", br(),
             p(em("Adjust all settings here. Switching to another tab applies them ",
                  "and recomputes all results.")),
             fluidRow(
               column(4,
                      h4("1. Data"),
                      checkboxInput("use_example", "Use simulated example data", TRUE),
                      fileInput("file", "Data file (all file types allowed)"),
                      radioButtons("sep", "Separator",
                                   c("Tab" = "\t", "Comma" = ",", "Semicolon" = ";"),
                                   selected = "\t", inline = TRUE),
                      uiOutput("map_ui"),
                      checkboxInput("env_numeric", "Environment is a quantitative variable", TRUE)
               ),
               column(4,
                      h4("2. Elements of the graph"),
                      checkboxInput("show_reps",  "Individual replicates", FALSE),
                      sliderInput("jitter", "Horizontal jitter of replicates", 0, 0.05, 0.01, step = 0.005),
                      checkboxInput("show_means", "Genotype means per environment", TRUE),
                      conditionalPanel("input.show_means",
                                       selectInput("bar_type", "Bars around the means", bar_choices, selected = "se"),
                                       checkboxInput("show_mean_line", "Connect means (dotted line)", FALSE)),
                      checkboxInput("show_rn", "Calculated reaction norm", TRUE),
                      conditionalPanel("input.show_rn",
                                       selectInput("model", "Model used for the reaction norm", model_choices),
                                       conditionalPanel("input.model == 'spline'",
                                                        sliderInput("spline_df", "Spline degrees of freedom", 2, 6, 3, step = 1)),
                                       checkboxInput("show_ci", "Confidence band (fixed-effects fit only)", FALSE),
                                       conditionalPanel("input.show_ci",
                                                        sliderInput("ci_level", "Confidence level", 0.80, 0.99, 0.95, step = 0.01)))
               ),
               column(4,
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
                      selectizeInput("genos", "Genotypes shown", choices = NULL, multiple = TRUE),
                      actionButton("reload_genos", "Reload genotype list"),
                      br(), br(),
                      checkboxInput("facet",  "One panel per genotype", FALSE),
                      checkboxInput("legend", "Show legend (untick to deactivate)", TRUE),
                      sliderInput("font_size", "Font size in plot (pt)", 6, 30, 14, step = 1),
                      selectizeInput("font_family", "Font", choices = fonts_available,
                                     selected = default_font(fonts_available))
               )
             )
    ),
    
    # ------------------------------------------------------- Plot ---------
    tabPanel("Plot", value = "Plot", br(),
             helpText("Drag the lower-right corner of the frame to resize the preview. ",
                      "Its proportions always match the export size below, and on screen ",
                      "it never exceeds 70 % of the browser window."),
             div(id = "plot_frame", imageOutput("plot_img", width = "100%", height = "100%")),
             br(),
             verbatimTextOutput("size_info"),
             wellPanel(
               fluidRow(
                 column(3, selectInput("img_fmt", "Image format", format_choices, "pdf")),
                 column(2, numericInput("img_w", "Width (cm)",  23,   min = 3, max = 150, step = 0.5)),
                 column(2, numericInput("img_h", "Height (cm)", 16.6, min = 3, max = 150, step = 0.5)),
                 column(2, numericInput("img_dpi", "Resolution (dpi)", 300, min = 72, max = 1200)),
                 column(3, br(), downloadButton("dl_plot", "Download plot"))
               ),
               radioButtons("fix_dim", "Keep fixed when reshaping the preview by dragging",
                            c("Width" = "w", "Height" = "h"), selected = "w", inline = TRUE),
               helpText("Dragging the frame changes the other dimension in the fields above. ",
                        "Changing width or height in the fields changes the proportions of the ",
                        "preview only (it is shown as large as possible). Resolution applies ",
                        "to raster formats (PNG, TIFF, JPEG).")
             ),
             h4("Settings used for this graph"),
             verbatimTextOutput("settings_txt")
    ),
    
    # ------------------------------------------------------------ ANOVA -----
    tabPanel("ANOVA", value = "ANOVA", br(), uiOutput("aov_ui")),
    
    # ---------------------------------------------------- Model details -----
    tabPanel("Model details", value = "Model details", br(),
             verbatimTextOutput("model_formula"),
             verbatimTextOutput("model_summary")),
    
    # ------------------------------------------------------------- Data -----
    tabPanel("Data", value = "Data", br(), tableOutput("data_head"))
  ),
  tags$script(HTML(plot_frame_js))
)

# --------------------------------------------------------------- server -----

server <- function(input, output, session) {
  
  # =========================================================================
  #  Live part (Setup tab): reading data, column mapping, labels
  # =========================================================================
  observeEvent(input$file, updateCheckboxInput(session, "use_example", value = FALSE))
  
  raw <- reactive({
    if (isTRUE(input$use_example) || is.null(input$file)) {
      simulate_example()
    } else {
      read.csv(input$file$datapath, sep = input$sep, stringsAsFactors = FALSE,
               check.names = FALSE)
    }
  })
  
  # remember whether a label was typed by the user (then never auto-change it)
  touched <- reactiveValues(x = FALSE, y = FALSE, ux = FALSE)
  auto    <- reactiveValues(x = NULL,  y = NULL,  ux = NULL)
  
  output$map_ui <- renderUI({
    nms <- names(raw())
    pc  <- pick_cols(nms)
    ed <- env_defaults(pc$e)
    lx <- if (isolate(touched$x))  isolate(input$lab_x)  else ed$label
    ly <- if (isolate(touched$y))  isolate(input$lab_y)  else pc$y
    ux <- if (isolate(touched$ux)) isolate(input$unit_x) else ed$unit
    uy <- isolate(input$unit_y) %||% UNIT_DEFAULT
    tagList(
      selectInput("col_g", "Genotype column",    nms, pc$g),
      selectInput("col_e", "Environment column", nms, pc$e),
      textInput("lab_x", "Printed axis label (x axis)", lx),
      textInput("unit_x", "Unit of x axis", ux),
      selectInput("col_r", "Replicate column",   nms, pc$r),
      selectInput("col_y", "Trait column",       nms, pc$y),
      textInput("lab_y", "Printed axis label (y axis)", ly),
      textInput("unit_y", "Unit of y axis", uy)
    )
  })
  
  observeEvent(input$col_e, {
    ed <- env_defaults(input$col_e)
    if (!touched$x) {
      auto$x <- ed$label
      updateTextInput(session, "lab_x", value = ed$label)
    }
    if (!touched$ux) {
      auto$ux <- ed$unit
      updateTextInput(session, "unit_x", value = ed$unit)
    }
  })
  observeEvent(input$col_y, {
    if (!touched$y) {
      auto$y <- input$col_y
      updateTextInput(session, "lab_y", value = input$col_y)
    }
  })
  observeEvent(input$lab_x, {
    if (!is.null(auto$x) && !identical(input$lab_x, auto$x)) touched$x <- TRUE
  })
  observeEvent(input$unit_x, {
    if (!is.null(auto$ux) && !identical(input$unit_x, auto$ux)) touched$ux <- TRUE
  })
  observeEvent(input$lab_y, {
    if (!is.null(auto$y) && !identical(input$lab_y, auto$y)) touched$y <- TRUE
  })
  
  observeEvent(input$col_e, {
    updateCheckboxInput(session, "env_numeric", value = is.numeric(raw()[[input$col_e]]))
  })
  
  # genotype list (live) + reload button
  geno_levels <- reactive({
    req(input$col_g)
    r <- raw(); req(input$col_g %in% names(r))
    lv <- unique(as.character(r[[input$col_g]]))
    lv[!is.na(lv)]
  })
  observeEvent(list(geno_levels(), input$reload_genos), {
    lv <- geno_levels()
    updateSelectizeInput(session, "genos", choices = lv, selected = lv)
  })
  
  # =========================================================================
  #  Applying the setup: snapshot of ALL settings when leaving the Setup tab
  # =========================================================================
  cfg <- reactiveVal(NULL)
  prev_tab <- reactiveVal("Setup")
  
  observeEvent(input$tabs, {
    if (prev_tab() == "Setup" && input$tabs != "Setup") {
      s <- isolate(reactiveValuesToList(input))
      s$raw <- isolate(raw())
      cfg(s)
    }
    prev_tab(input$tabs)
  })
  
  conf <- function() {
    validate(need(!is.null(cfg()),
                  "Please set up the analysis on the 'Setup' tab first, then switch to this tab."))
    cfg()
  }
  
  # =========================================================================
  #  Everything below only uses the applied settings (conf())
  # =========================================================================
  
  # ---- standardised data ----------------------------------------------
  # G = genotype factor, E = numeric environment position, Ef = environment factor
  dat <- reactive({
    C <- conf()
    validate(need(!is.null(C$col_g), "Please select the data columns on the Setup tab."))
    cols <- c(C$col_g, C$col_e, C$col_r, C$col_y)
    validate(need(!anyDuplicated(cols), "Please map four different columns."))
    r <- C$raw
    d <- data.frame(G = as.character(r[[C$col_g]]),
                    E_raw = r[[C$col_e]],
                    R = r[[C$col_r]],
                    y = suppressWarnings(as.numeric(r[[C$col_y]])),
                    stringsAsFactors = FALSE)
    d <- d[complete.cases(d), ]
    validate(need(nrow(d) > 0, "No complete rows. Is the trait column numeric?"))
    
    labels <- NULL
    if (isTRUE(C$env_numeric)) {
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
  
  # ---- model fitting ---------------------------------------------------
  mod <- reactive({
    C <- conf(); d <- dat(); m <- C$model; gxe <- C$gxe
    nG <- nlevels(d$G); nE <- nlevels(d$Ef)
    validate(
      need(nG >= 2, "Need at least two genotypes."),
      need(nE >= 2, "Need at least two environments."),
      need(isTRUE(C$env_numeric) || m == "means",
           "Regression-type models need a quantitative environment. Choose 'Genotype means' or tick the quantitative option."),
      need(!(gxe == "random" && m == "fw"),
           "Finlay-Wilkinson is only available with fixed G\u00d7E."),
      need(nE >= switch(m, means = 2, linear = 2, quad = 3, spline = C$spline_df + 1, fw = 2),
           "Too few environments for this model.")
    )
    
    if (m == "fw") d$Eidx <- ave(d$y, d$E) - mean(d$y)    # environmental index
    
    term <- switch(m,
                   means  = "Ef",
                   linear = "E",
                   quad   = "poly(E, 2)",
                   spline = sprintf("ns(E, df = %d)", C$spline_df),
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
    if (gxe == "fixed" && C$aov_type == "III") {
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
    C <- conf()
    mm <- mod(); d <- mm$d; fit <- mm$fit; m <- mm$m
    envs <- sort(unique(d$E))
    Eseq <- if (m %in% c("means", "fw") || !isTRUE(C$env_numeric)) {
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
      tc <- qt(1 - (1 - C$ci_level) / 2, p$df)
      grid$lwr <- p$fit - tc * p$se.fit
      grid$upr <- p$fit + tc * p$se.fit
    } else {
      grid$fit <- as.numeric(predict(fit, grid, re.form = NULL))
    }
    grid
  })
  
  # ---- plot ------------------------------------------------------------
  plot_obj <- reactive({
    C <- conf()
    d0 <- dat()
    validate(need(length(C$genos) > 0, "No genotype selected (Setup tab)."))
    d <- d0[d0$G %in% C$genos, ]
    validate(need(nrow(d) > 0, "No data for the selected genotypes."))
    xr <- diff(range(d$E)); if (xr == 0) xr <- 1
    
    p <- ggplot(mapping = aes(x = E, colour = G, fill = G))
    
    if (isTRUE(C$show_rn)) {
      pr <- preds(); pr <- pr[pr$G %in% C$genos, ]
      if (isTRUE(C$show_ci) && "lwr" %in% names(pr) && C$gxe == "fixed") {
        p <- p + geom_ribbon(data = pr, aes(ymin = lwr, ymax = upr), alpha = 0.15, colour = NA)
      }
      p <- p + geom_line(data = pr, aes(y = fit), linewidth = 1)
    }
    if (isTRUE(C$show_reps)) {
      p <- p + geom_point(data = d, aes(y = y), alpha = 0.5, size = 1.8,
                          position = position_jitter(width = C$jitter * xr, height = 0, seed = 1))
    }
    if (isTRUE(C$show_means)) {
      pct <- suppressWarnings(as.numeric(C$bar_type))
      probs <- if (is.na(pct)) c(0.25, 0.75) else c(pct, 100 - pct) / 100
      mn <- do.call(data.frame, aggregate(y ~ G + E, data = d,
                                          FUN = function(v) c(mean = mean(v),
                                                              se   = sd(v) / sqrt(length(v)),
                                                              lo   = unname(quantile(v, probs[1])),
                                                              hi   = unname(quantile(v, probs[2])))))
      if (isTRUE(C$show_mean_line)) {
        p <- p + geom_line(data = mn, aes(y = y.mean), linetype = "dotted")
      }
      if (C$bar_type != "none") {
        if (C$bar_type == "se") {
          mn$ymin <- mn$y.mean - mn$y.se
          mn$ymax <- mn$y.mean + mn$y.se
        } else {
          mn$ymin <- mn$y.lo
          mn$ymax <- mn$y.hi
        }
        p <- p + geom_errorbar(data = mn, aes(ymin = ymin, ymax = ymax), width = 0.02 * xr)
      }
      p <- p + geom_point(data = mn, aes(y = y.mean), size = 3.5, shape = 21, colour = "black")
    }
    
    labs_env <- attr(d0, "env_labels")
    if (!is.null(labs_env)) {
      p <- p + scale_x_continuous(breaks = seq_along(labs_env), labels = labs_env)
    }
    p <- p +
      labs(x = axis_label(C$lab_x, C$unit_x, C$col_e),
           y = axis_label(C$lab_y, C$unit_y, C$col_y),
           colour = "Genotype", fill = "Genotype") +
      theme_bw(base_size = C$font_size %||% 14, base_family = C$font_family %||% "sans")
    if (isTRUE(C$facet)) p <- p + facet_wrap(~G)
    if (!isTRUE(C$legend)) p <- p + theme(legend.position = "none")
    p
  })
  
  # ---- preview: drawn with the export device at the export size ---------
  # The image is rendered at width x height inches (so fonts and proportions
  # are exactly those of the download) and scaled by the browser to the frame.
  output$plot_img <- renderImage({
    p <- plot_obj()
    w <- input$img_w; h <- input$img_h
    validate(need(is.numeric(w) && is.numeric(h) && !is.na(w) && !is.na(h) && w > 0 && h > 0,
                  "Please enter a valid width and height."))
    eff_dpi <- min(150, 2200 / (max(w, h) / 2.54))
    f <- tempfile(fileext = ".png")
    ggsave(f, p, device = "png", width = w, height = h, units = "cm", dpi = eff_dpi)
    list(src = f, contentType = "image/png", alt = "Preview of the reaction norm plot")
  }, deleteFile = TRUE)
  
  # width/height fields -> the frame gets the new proportions and is enlarged
  # to the maximum size (70 % of the window). If the field was changed by
  # dragging the frame, the frame is left as the user made it.
  from_drag <- reactiveVal(FALSE)
  observeEvent(list(input$img_w, input$img_h), {
    w <- input$img_w; h <- input$img_h
    req(is.numeric(w), is.numeric(h), !is.na(w), !is.na(h), w > 0, h > 0)
    dragged <- from_drag()
    from_drag(FALSE)
    session$sendCustomMessage("set_ratio", list(ratio = w / h, maximize = !dragged))
  }, ignoreInit = TRUE)
  
  # dragging the frame -> height field (width stays), so the proportions match
  observeEvent(input$frame_dim, {
    f <- input$frame_dim; w <- input$img_w; h <- input$img_h
    req(is.numeric(w), is.numeric(h), !is.na(w), !is.na(h), w > 0, h > 0, f$w > 0, f$h > 0)
    if (abs((f$w / f$h) / (w / h) - 1) > 0.01) {
      if (identical(input$fix_dim, "h")) {
        # height fixed -> the width field follows the frame
        new_w <- round(h * f$w / f$h, 1)
        if (!isTRUE(all.equal(new_w, w))) {
          from_drag(TRUE)
          updateNumericInput(session, "img_w", value = new_w)
        }
      } else {
        # width fixed (default) -> the height field follows the frame
        new_h <- round(w * f$h / f$w, 1)
        if (!isTRUE(all.equal(new_h, h))) {
          from_drag(TRUE)
          updateNumericInput(session, "img_h", value = new_h)
        }
      }
    }
  })
  
  output$size_info <- renderText({
    f <- input$frame_dim
    w <- input$img_w; h <- input$img_h; dpi <- input$img_dpi
    req(is.numeric(w), is.numeric(h), is.numeric(dpi), !is.na(w), !is.na(h), !is.na(dpi))
    scr <- if (is.null(f)) "n/a" else sprintf("%d \u00d7 %d px", round(f$w), round(f$h))
    scale_txt <- if (is.null(f)) "" else sprintf("   (%.1f screen px per export cm)", f$w / w)
    raster <- input$img_fmt %in% c("png", "tiff", "jpeg")
    paste0(
      "Plot on screen:  ", scr, scale_txt, "\n",
      "Export size:     ", sprintf("%.1f \u00d7 %.1f cm", w, h),
      "  =  ", sprintf("%d \u00d7 %d px at %d dpi", round(w / 2.54 * dpi), round(h / 2.54 * dpi), round(dpi)),
      if (!raster) sprintf("\n(%s is a vector format: the pixel size only matters for raster formats.)",
                           toupper(input$img_fmt)) else ""
    )
  })
  
  output$dl_plot <- downloadHandler(
    filename = function() paste0("reaction_norms.", input$img_fmt),
    content  = function(file) {
      ggsave(file, plot_obj(), device = device_for(input$img_fmt), units = "cm",
             width = input$img_w, height = input$img_h, dpi = input$img_dpi)
    }
  )
  
  # ---- settings text (shown below the plot, not part of it) ------------
  output$settings_txt <- renderText({
    C <- conf(); d <- dat()
    yn <- function(x) if (isTRUE(x)) "yes" else "no"
    bar_lab <- if (C$bar_type == "none") {
      "none"
    } else if (C$bar_type == "se") {
      "mean \u00b1 SE"
    } else {
      paste0(C$bar_type, "th \u2013 ", 100 - as.numeric(C$bar_type), "th percentile")
    }
    src <- if (isTRUE(C$use_example) || is.null(C$file)) {
      "simulated example data"
    } else {
      sprintf("%s (separator: %s)", C$file$name,
              switch(C$sep, "\t" = "tab", "," = "comma", ";" = "semicolon"))
    }
    cell <- table(d$G, d$Ef); cell <- cell[cell > 0]
    model_txt <- tryCatch(paste(deparse(formula(mod()$fit)), collapse = " "),
                          error = function(e) "(model could not be fitted)")
    shown <- C$genos
    geno_txt <- sprintf("%d of %d%s", length(shown), nlevels(d$G),
                        if (length(shown) <= 20) paste0(": ", paste(shown, collapse = ", ")) else "")
    
    lines <- c(
      "DATA",
      sprintf("  Source:                %s", src),
      sprintf("  Rows used:             %d  (%d genotypes, %d environments, %d\u2013%d replicates per G\u00d7E cell)",
              nrow(d), nlevels(d$G), nlevels(d$Ef), min(cell), max(cell)),
      sprintf("  Genotype column:       %s", C$col_g),
      sprintf("  Environment column:    %s  (treated as %s)", C$col_e,
              if (isTRUE(C$env_numeric)) "quantitative" else "categorical"),
      sprintf("  Replicate column:      %s", C$col_r),
      sprintf("  Trait column:          %s", C$col_y),
      "",
      "AXES",
      sprintf("  x axis label:          %s", axis_label(C$lab_x, C$unit_x, C$col_e)),
      sprintf("  y axis label:          %s", axis_label(C$lab_y, C$unit_y, C$col_y)),
      "",
      "GRAPH ELEMENTS",
      sprintf("  Individual replicates: %s%s", yn(C$show_reps),
              if (isTRUE(C$show_reps)) sprintf("  (jitter %.3f)", C$jitter) else ""),
      sprintf("  Genotype means:        %s", yn(C$show_means)),
      if (isTRUE(C$show_means)) sprintf("  Bars around means:     %s", bar_lab),
      if (isTRUE(C$show_means)) sprintf("  Connected means:       %s", yn(C$show_mean_line)),
      sprintf("  Reaction norm:         %s", yn(C$show_rn)),
      if (isTRUE(C$show_rn)) sprintf("  Reaction norm model:   %s%s",
                                     names(model_choices)[model_choices == C$model],
                                     if (C$model == "spline") sprintf(" (df = %d)", C$spline_df) else ""),
      if (isTRUE(C$show_rn)) sprintf("  Confidence band:       %s%s", yn(C$show_ci),
                                     if (isTRUE(C$show_ci)) sprintf(" (level %.2f%s)", C$ci_level,
                                                                    if (C$gxe == "random") "; not available for random G\u00d7E" else "") else ""),
      "",
      "GENOTYPE \u00d7 ENVIRONMENT",
      sprintf("  G\u00d7E treated as:       %s", C$gxe),
      if (C$gxe == "fixed") sprintf("  Sums of squares:       Type %s", C$aov_type),
      sprintf("  Model formula:         %s", model_txt),
      "",
      "DISPLAY",
      sprintf("  Genotypes shown:       %s", geno_txt),
      sprintf("  Panel per genotype:    %s", yn(C$facet)),
      sprintf("  Legend:                %s", yn(C$legend)),
      sprintf("  Font:                  %s, %s pt", C$font_family %||% "sans", C$font_size %||% 14),
      "",
      "EXPORT (current values)",
      sprintf("  Format:                %s", toupper(input$img_fmt)),
      sprintf("  Fixed when dragging:   %s", if (identical(input$fix_dim, "h")) "height" else "width"),
      sprintf("  Size:                  %s \u00d7 %s cm at %s dpi", input$img_w, input$img_h, input$img_dpi)
    )
    paste(unlist(lines), collapse = "\n")
  })
  
  # ---- ANOVA -----------------------------------------------------------
  output$aov_ui <- renderUI({
    C <- conf()
    if (C$gxe == "fixed") {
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
    C <- conf(); mm <- mod(); req(mm$gxe == "fixed")
    tab <- tryCatch(
      if (C$aov_type == "I") stats::anova(mm$fit) else car::Anova(mm$fit, type = C$aov_type),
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
  output$data_head <- renderTable(head(conf()$raw, 50))
}

shinyApp(ui, server)