#
# Phemulator parameter explorer (Shiny).
#
# Explore how the simulation parameters shape the phenotype, then export them as a config file
# for the command-line tool:  phemulator --config phemulator_config.json ...
# The model lives in R/model.R (loaded automatically by Shiny) and mirrors the Python tool.
#
# Author: Marcin Kierczak (marcin.kierczak AT scilifelab.se)

library(shiny)
library(bslib)
library(ggplot2)
library(kableExtra)

d <- default_params()

# Colour-blind-safe (Okabe-Ito) palette with a fixed meaning: variant classes keep their colour in
# the sidebar, the effect plot and the genotype table; everything else is neutral or one accent.
pal <- c(rare = "#D55E00",    # vermilion
         common = "#0072B2",  # blue
         pheno = "#44546A",   # slate: the simulated phenotype
         noise = "#9AA3AE",   # grey: noise is not a variant class
         varexp = "#009E73")  # bluish green: variance explained

theme_set(theme_bw(base_size = 17) +
            theme(panel.grid.minor = element_blank(),
                  strip.background = element_rect(fill = "grey95"),
                  strip.text = element_text(face = "bold")))

css <- sprintf('
  .accordion-item[data-value="Rare variants"]   { border-left: 6px solid %s; }
  .accordion-item[data-value="Common variants"] { border-left: 6px solid %s; }
  .accordion-button { font-size: 1.15rem; font-weight: 600; }
  .bslib-value-box .value-box-title { font-size: 1.15rem; }
  .bslib-value-box .value-box-value { font-size: 2.6rem; }
  .card-header { font-size: 1.15rem; font-weight: 600; }
  /* space between blocks */
  main.bslib-page-main { padding: 1.5rem; }
  .bslib-page-main .bslib-grid { margin-bottom: 1.5rem; }
  .card { box-shadow: 0 1px 4px rgba(31, 41, 51, 0.10); border-color: #E3E1DA; }
  .accordion-item { margin-bottom: 0.5rem; border-radius: 0.4rem; overflow: hidden; }
', pal[["rare"]], pal[["common"]])

# Slider without tick labels: the handle shows the value, the grid only adds clutter.
slider <- function(id, label, min, max, step, value) {
  sliderInput(id, label, min = min, max = max, step = step, value = value, ticks = FALSE)
}

# Colours of the variant classes: rare and common keep theirs, custom classes take the rest in order.
class_colours <- function(types) {
  types <- unique(as.character(types))
  extra <- c("#CC79A7", "#E69F00", "#56B4E9", "#D55E00", "#0072B2", "#999933", "#882255", "#44AA99")
  custom <- setdiff(types, c("rare", "common"))
  cols <- c(pal[c("rare", "common")], setNames(extra[(seq_along(custom) - 1) %% length(extra) + 1], custom))
  cols[types]
}

plot_card <- function(title, output_id) {
  card(full_screen = TRUE, card_header(title), plotOutput(output_id, height = "360px"))
}

ui <- page_sidebar(
  title = tagList(
    "Phemulator parameter explorer",
    tooltip(span(" ⓘ", class = "text-muted"),
            paste("Preview of the additive model used by the phemulator command-line tool.",
                  "Genotypes are drawn at one typical MAF per variant class; the tool itself uses",
                  "the real variants of a region."))
  ),
  window_title = "Phemulator",
  # Off-white page, white cards so the blocks stand out from the background.
  theme = bs_add_variables(
    bs_theme(version = 5, bg = "#F4F3EF", fg = "#1F2933", primary = pal[["pheno"]],
             `font-size-base` = "1.1rem"),
    "card-bg" = "#FFFFFF"
  ),
  fillable = FALSE,
  tags$head(tags$style(HTML(css))),

  sidebar = sidebar(
    width = 440,
    downloadButton("download_config", "Export config for phemulator", class = "btn-primary w-100"),
    p("Saves phemulator_config.json; use it with ", code("phemulator --config"), ".",
      class = "text-muted small mb-0"),

    accordion(
      id = "controls", multiple = TRUE, open = c("Rare variants", "Common variants"),

      accordion_panel(
        "Rare variants",
        slider("num_rare", "Number of causal variants:", 0, 10, 1, d$num_rare),
        slider("maf_rare", "Typical MAF (preview only):", 0.001, 0.2, 0.001, d$maf_rare),
        layout_columns(
          slider("rare_eff_mean", "Effect mean:", -5, 5, 0.1, d$rare_eff_mean),
          slider("rare_eff_std_dev", "Effect SD:", 0, 3, 0.05, d$rare_eff_std_dev)
        ),
        slider("rare_protective_fraction", "Protective fraction (sign reversed):", 0, 1, 0.05, d$rare_protective_fraction),
        selectInput("rare_coding", "Genotype coding:", c("additive", "dominant", "recessive"), d$rare_coding)
      ),

      accordion_panel(
        "Common variants",
        slider("num_common", "Number of causal variants:", 0, 10, 1, d$num_common),
        slider("maf_common", "Typical MAF (preview only):", 0.02, 0.5, 0.01, d$maf_common),
        layout_columns(
          slider("common_eff_mean", "Effect mean:", -5, 5, 0.05, d$common_eff_mean),
          slider("common_eff_std_dev", "Effect SD:", 0, 3, 0.01, d$common_eff_std_dev)
        ),
        slider("common_protective_fraction", "Protective fraction (sign reversed):", 0, 1, 0.05, d$common_protective_fraction),
        selectInput("common_coding", "Genotype coding:", c("additive", "dominant", "recessive"), d$common_coding)
      ),

      accordion_panel(
        "Custom variant classes",
        checkboxInput("use_classes", "Define classes (replaces the rare/common pair above)", d$use_classes),
        conditionalPanel("input.use_classes",
          textAreaInput("classes_text", "One class per line:", d$classes_text, rows = 5, width = "100%"),
          p("Same syntax as the tool's ", code("--class"), ": name, num, maf_min, maf_max, eff_mean, ",
            "eff_std_dev, protective_fraction, coding (a name, or three values for genotypes 0/1/2 such as 0:1:0 for overdominance) and label. Labels need an annotation table ",
            "(", code("--annotation_file"), ") and are not used in this preview, where the typical MAF ",
            "of a class is the middle of its MAF range.", class = "text-muted small"))
      ),

      accordion_panel(
        "MAF threshold",
        slider("threshold", "Rare if MAF ≤ threshold, common above:", 0.01, 0.2, 0.01, d$threshold)
      ),

      accordion_panel(
        "Frequency dependence",
        checkboxInput("use_alpha", "Scale effects by allele frequency", d$use_alpha),
        conditionalPanel("input.use_alpha",
          slider("alpha", "alpha:", -2, 1, 0.1, d$alpha),
          p("Each effect is multiplied by (2p(1-p))^(alpha/2). alpha = -1 gives every variant about ",
            "the same variance (rarer variants get larger effects); 0 changes nothing. In this ",
            "preview p is the typical MAF of the class.", class = "text-muted small"))
      ),

      accordion_panel(
        "Noise and trait",
        checkboxInput("use_h2", "Target variance explained (h2) instead of fixed noise", d$use_h2),
        conditionalPanel("input.use_h2",
          slider("h2", "h2:", 0.01, 0.99, 0.01, d$h2)),
        conditionalPanel("!input.use_h2",
          layout_columns(
            slider("err_mean", "Noise mean:", 0, 0.5, 0.01, d$err_mean),
            slider("err_sd", "Noise SD:", 0, 1, 0.01, d$err_sd)
          )),
        checkboxInput("use_prevalence", "Binary trait (liability threshold)", d$use_prevalence),
        conditionalPanel("input.use_prevalence",
          slider("prevalence", "Prevalence:", 0.01, 0.5, 0.01, d$prevalence)),
        checkboxInput("use_penetrance", "Binary trait (Mendelian: fixed penetrance for carriers)", d$use_penetrance),
        conditionalPanel("input.use_penetrance",
          slider("penetrance", "Penetrance (carriers of any causal allele):", 0.01, 1, 0.01, d$penetrance),
          slider("phenocopy", "Phenocopy rate (non-carriers):", 0, 0.5, 0.01, d$phenocopy),
          p("Replaces the liability model: no h2 or prevalence. The prevalence follows from the ",
            "carrier frequency.", class = "text-muted small")),
        checkboxInput("use_ascertainment", "Case-control ascertainment (binary traits)", d$use_ascertainment),
        conditionalPanel("input.use_ascertainment",
          layout_columns(
            numericInput("n_cases", "Cases:", d$n_cases, min = 1, step = 50),
            numericInput("n_controls", "Controls:", d$n_controls, min = 1, step = 50)),
          p("Everyone else gets NA. Needs enough cases in the preview cohort (raise the number of ",
            "individuals or the prevalence).", class = "text-muted small"))
      ),

      accordion_panel(
        "Extra files from the tool",
        numericInput("n_null", "Null phenotypes to write (0 = none):", d$n_null, min = 0, step = 50),
        checkboxInput("mask_causal", "Write the list of causal variants (to analyse without them)", d$mask_causal),
        p("Relatedness (kinship background), spike-in on a real phenotype and VCF input depend on the ",
          "real cohort and are only available in the command-line tool.", class = "text-muted small")
      ),

      accordion_panel(
        "Preview",
        slider("N", "Number of individuals:", 1000, 10000, 1000, d$N),
        slider("num_sim", "Number of simulations:", 1, 100, 1, d$num_sim),
        numericInput("seed", "Random seed (preview only):", value = d$seed, step = 1)
      )
    )
  ),

  layout_columns(
    fill = FALSE, gap = "1.5rem", col_widths = breakpoints(sm = 12, lg = c(4, 4, 4)),
    value_box("Variance explained", textOutput("varexp_value", inline = TRUE),
              textOutput("varexp_detail"),
              theme = value_box_theme(bg = pal[["varexp"]], fg = "#FFFFFF")),
    value_box("Causal variants", textOutput("variants_value", inline = TRUE),
              textOutput("variants_detail"),
              theme = value_box_theme(bg = pal[["pheno"]], fg = "#FFFFFF")),
    value_box("Phenotype", textOutput("trait_value", inline = TRUE),
              textOutput("trait_detail"),
              theme = value_box_theme(bg = pal[["pheno"]], fg = "#FFFFFF"))
  ),

  layout_columns(
    fill = FALSE, gap = "1.5rem", col_widths = breakpoints(sm = 12, lg = c(8, 4)),
    plot_card("Simulated phenotype", "phenos"),
    plot_card("Phenotype spread", "phenos2")
  ),
  layout_columns(
    fill = FALSE, gap = "1.5rem", col_widths = breakpoints(sm = 12, lg = c(7, 5)),
    plot_card("Simulated effect sizes (all simulations)", "effects"),
    plot_card("Noise per individual", "errors")
  ),
  layout_columns(
    fill = FALSE, gap = "1.5rem", col_widths = breakpoints(sm = 12, lg = c(6, 6)),
    plot_card("Variance explained across simulations", "varexp_plot"),
    card(card_header("Genotypes of the first simulation"),
         div(style = "overflow-x: auto;", htmlOutput("genos")))
  ),

  accordion(
    open = FALSE,
    accordion_panel(
      "Run it with the command-line tool",
      p("Download the config (button at the top of the sidebar) and run:"),
      verbatimTextOutput("cli"),
      p("Config (", code("phemulator_config.json"), "):"),
      verbatimTextOutput("config")
    )
  )
)

server <- function(input, output, session) {
  # Slider changes are debounced: every redraw simulates `num_sim` cohorts.
  params <- debounce(reactive({
    p <- default_params()
    for (name in names(p)) {
      if (!is.null(input[[name]])) p[[name]] <- input[[name]]
    }
    p$seed <- if (is.na(input$seed)) d$seed else as.integer(input$seed)
    p
  }), 250)

  # One fixed seed drives all draws, so moving a slider changes the plots smoothly instead of
  # re-rolling everything.
  sim <- reactive({
    p <- params()
    validate(need(length(check_params(p)) == 0, paste(check_params(p), collapse = "\n")))
    tryCatch(simulate_replicates(p), error = function(e) validate(need(FALSE, conditionMessage(e))))
  })

  binary <- reactive(isTRUE(params()$use_prevalence) || isTRUE(params()$use_penetrance))

  # --- value boxes ---------------------------------------------------------------------------
  output$varexp_value <- renderText(sprintf("%.0f%%", 100 * mean(sim()$varexp, na.rm = TRUE)))
  output$varexp_detail <- renderText({
    v <- sim()$varexp
    scale <- if (binary()) "liability scale" else "phenotype"
    # Text rendered by the server stays ASCII so it displays correctly in any R locale.
    range <- if (length(v) > 1) sprintf(", range %.0f to %.0f%%", 100 * min(v), 100 * max(v)) else ""
    sprintf("%s; mean of %d simulation(s)%s", scale, length(v), range)
  })
  output$variants_value <- renderText({
    p <- params()
    if (isTRUE(p$use_classes)) {
      t <- table(factor(sim()$first$type, levels = unique(sim()$first$type)))
      paste(sprintf("%d %s", t, names(t)), collapse = " + ")
    } else sprintf("%d rare + %d common", p$num_rare, p$num_common)
  })
  output$variants_detail <- renderText({
    if (isTRUE(params()$use_classes)) "custom classes" else sprintf("rare variants: MAF up to %.2f", params()$threshold)
  })
  output$trait_value <- renderText({
    y <- sim()$first$y
    if (binary()) sprintf("%.0f%% cases", 100 * mean(y, na.rm = TRUE)) else sprintf("SD %.2f", sd(y))
  })
  output$trait_detail <- renderText({
    p <- params()
    if (isTRUE(p$use_ascertainment)) sprintf("ascertained: %d cases + %d controls of %d", p$n_cases, p$n_controls, length(sim()$first$y))
    else if (isTRUE(p$use_penetrance)) sprintf("Mendelian: penetrance %.2f, phenocopy %.2f", p$penetrance, p$phenocopy)
    else if (isTRUE(p$use_h2)) sprintf("noise scaled to h2 = %.2f", p$h2)
    else sprintf("noise ~ N(%.2f, %.2f)", p$err_mean, p$err_sd)
  })

  # --- plots ---------------------------------------------------------------------------------
  output$phenos <- renderPlot({
    x <- data.frame(phenos = sim()$first$y)
    x <- x[!is.na(x$phenos), , drop = FALSE]
    if (binary()) {
      x$status <- factor(x$phenos, levels = 0:1, labels = c("control", "case"))
      ggplot(x, aes(x = status, fill = status)) + geom_bar() +
        scale_fill_manual(values = c(control = pal[["noise"]], case = pal[["pheno"]]), guide = "none") +
        labs(x = NULL, y = "count")
    } else {
      ggplot(x, aes(x = phenos)) +
        geom_histogram(colour = "white", fill = pal[["pheno"]], bins = 30) +
        labs(x = "phenotype", y = "count")
    }
  })

  output$phenos2 <- renderPlot({
    validate(need(!binary(), "Not shown for binary traits."))
    ggplot(data.frame(phenos = sim()$first$y), aes(x = "", y = phenos)) +
      geom_boxplot(fill = pal[["pheno"]], alpha = 0.6, colour = pal[["pheno"]]) +
      labs(x = NULL, y = "phenotype")
  })

  output$effects <- renderPlot({
    eff <- sim()$effects
    eff$type <- factor(eff$type, levels = unique(sim()$first$type))
    ggplot(eff, aes(x = beta, fill = type)) +
      geom_histogram(colour = "white", bins = 30) +
      facet_wrap(~type, nrow = 1, scales = "free") +   # free scales: the two classes differ in spread
      scale_fill_manual(values = class_colours(levels(eff$type)), guide = "none") +
      labs(x = "effect size", y = "count")
  })

  output$errors <- renderPlot({
    validate(need(!is.null(sim()$first$errors), "No noise in the Mendelian model."))
    ggplot(data.frame(errors = sim()$first$errors), aes(x = errors)) +
      geom_histogram(colour = "white", fill = pal[["noise"]], bins = 30) +
      labs(x = "noise", y = "count")
  })

  output$varexp_plot <- renderPlot({
    ggplot(data.frame(r2 = sim()$varexp), aes(x = r2)) +
      geom_histogram(colour = "white", fill = pal[["varexp"]], bins = 20) +
      labs(x = "variance explained", y = "simulations")
  })

  # --- genotype table, coloured by variant class -----------------------------------------------
  output$genos <- renderUI({
    s <- sim()$first
    N <- nrow(s$G)
    shown <- apply(s$G[c(1:5, N), , drop = FALSE], c(1, 2), as.character)
    shown <- rbind(shown[1:5, , drop = FALSE], rep("...", ncol(s$G)), shown[6, , drop = FALSE])
    type_cells <- cell_spec(s$type, "html", color = "white", bold = TRUE,
                            background = unname(class_colours(s$type)[s$type]),
                            extra_css = "padding: 2px 8px; border-radius: 4px;")
    x <- rbind(type_cells, round(s$beta, 2), round(colMeans(s$G) / 2, 3), shown)
    colnames(x) <- paste0("SNP", seq_len(ncol(x)))
    rownames(x) <- c("type", "effect", "maf", paste0("ind_", 1:5), "ind_...", paste0("ind_", N))
    HTML(as.character(
      x %>% knitr::kable("html", escape = FALSE) %>%
        kable_styling("striped", full_width = TRUE, font_size = 13) %>%
        row_spec(c(2, 3), background = "#EEF0F2")
    ))
  })

  # --- export ----------------------------------------------------------------------------------
  output$cli <- renderText({
    p <- params()
    labelled <- isTRUE(p$use_classes) && grepl("label=", p$classes_text, fixed = TRUE)
    cli_command(annotation = labelled)
  })
  output$config <- renderText(config_json(params()))
  output$download_config <- downloadHandler(
    filename = function() "phemulator_config.json",
    content = function(file) writeLines(config_json(params()), file)
  )
}

shinyApp(ui = ui, server = server)
