#
# Phemulator parameter explorer (Shiny).
#
# Explore how the simulation parameters shape the phenotype, then export them as a config file
# for the command-line tool:  phemulator --config phemulator_config.json ...
# The model lives in R/model.R (loaded automatically by Shiny) and mirrors the Python tool.
#
# Author: Marcin Kierczak (marcin.kierczak AT scilifelab.se)

library(shiny)
library(ggplot2)
library(kableExtra)

d <- default_params()

ui <- fluidPage(
  titlePanel(title = "Phemulator parameter explorer", windowTitle = "Phemulator"),
  p("Preview of the additive model used by the ", code("phemulator"), " command-line tool. ",
    "Genotypes here are drawn at one typical MAF per variant class; the tool itself uses the real ",
    "variants of a region. Export the parameters at the bottom of the page."),

  sidebarLayout(
    sidebarPanel(
      h4("Causal variants"),
      sliderInput("num_rare", "Rare variants:", min = 0, max = 10, step = 1, value = d$num_rare),
      sliderInput("num_common", "Common variants:", min = 0, max = 10, step = 1, value = d$num_common),
      sliderInput("threshold", "MAF threshold (rare ≤ threshold < common):",
                  min = 0.01, max = 0.2, step = 0.01, value = d$threshold),
      sliderInput("maf_rare", "Typical rare MAF (preview only):",
                  min = 0.001, max = 0.2, step = 0.001, value = d$maf_rare),
      sliderInput("maf_common", "Typical common MAF (preview only):",
                  min = 0.02, max = 0.5, step = 0.01, value = d$maf_common),

      h4("Effect sizes (normal)"),
      sliderInput("rare_eff_mean", "Rare: mean", min = -5, max = 5, step = 0.1, value = d$rare_eff_mean),
      sliderInput("rare_eff_std_dev", "Rare: SD", min = 0, max = 3, step = 0.05, value = d$rare_eff_std_dev),
      sliderInput("common_eff_mean", "Common: mean", min = -5, max = 5, step = 0.05,
                  value = d$common_eff_mean),
      sliderInput("common_eff_std_dev", "Common: SD", min = 0, max = 3, step = 0.01,
                  value = d$common_eff_std_dev),

      h4("Noise"),
      checkboxInput("use_h2", "Target variance explained (h2) instead of fixed noise", d$use_h2),
      conditionalPanel("input.use_h2",
        sliderInput("h2", "h2:", min = 0.01, max = 0.99, step = 0.01, value = d$h2)),
      conditionalPanel("!input.use_h2",
        sliderInput("err_mean", "Mean error:", min = 0, max = 0.5, step = 0.01, value = d$err_mean),
        sliderInput("err_sd", "Error SD:", min = 0, max = 1, step = 0.01, value = d$err_sd)),

      h4("Binary trait"),
      checkboxInput("use_prevalence", "Make the trait binary (liability threshold)", d$use_prevalence),
      conditionalPanel("input.use_prevalence",
        sliderInput("prevalence", "Prevalence:", min = 0.01, max = 0.5, step = 0.01,
                    value = d$prevalence)),

      h4("Preview"),
      sliderInput("N", "Number of individuals:", min = 1000, max = 10000, step = 1000, value = d$N),
      sliderInput("num_sim", "Number of simulations:", min = 1, max = 100, value = d$num_sim),
      numericInput("seed", "Random seed (preview only):", value = d$seed, step = 1)
    ),

    mainPanel(
      fluidRow(
        splitLayout(cellWidths = c("70%", "25%"), plotOutput("phenos"), plotOutput("phenos2"))
      ),
      fluidRow(
        splitLayout(cellWidths = c("47.5%", "47.5%"), plotOutput("effects"), plotOutput("errors"))
      ),
      fluidRow(
        splitLayout(cellWidths = c("47.5%", "47.5%"), plotOutput("varexp_plot"), htmlOutput("genos"))
      ),
      textOutput("varexp"),
      hr(),
      h3("Run it with the command-line tool"),
      p("Download the config and run:"),
      verbatimTextOutput("cli"),
      p("Config (", code("phemulator_config.json"), "):"),
      verbatimTextOutput("config"),
      downloadButton("download_config", "Download phemulator_config.json")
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

  binary <- reactive(isTRUE(params()$use_prevalence))

  output$phenos <- renderPlot({
    x <- data.frame(phenos = sim()$first$y)
    if (binary()) {
      ggplot(x, aes(x = factor(phenos, levels = 0:1, labels = c("control", "case")))) +
        geom_bar(fill = "orange") + labs(x = "status", y = "count") + theme_bw()
    } else {
      ggplot(x, aes(x = phenos)) + geom_histogram(colour = "white", fill = "orange", bins = 30) +
        labs(x = "phenotype") + theme_bw()
    }
  })

  output$phenos2 <- renderPlot({
    req(!binary())
    ggplot(data.frame(phenos = sim()$first$y), aes(y = phenos)) +
      geom_boxplot(fill = "orange") + labs(y = "phenotype") + theme_bw()
  })

  output$effects <- renderPlot({
    ggplot(sim()$effects, aes(x = beta, fill = type)) +
      geom_histogram(colour = "white", bins = 30, position = "identity", alpha = 0.7) +
      scale_fill_manual(values = c(rare = "slateblue", common = "seagreen")) +
      labs(x = "simulated effect sizes (all simulations)") + theme_bw() +
      theme(legend.position = "top")
  })

  output$errors <- renderPlot({
    ggplot(data.frame(errors = sim()$first$errors), aes(x = errors)) +
      geom_histogram(colour = "white", fill = "olivedrab", bins = 30) +
      labs(x = "noise (per individual)") + theme_bw()
  })

  output$varexp_plot <- renderPlot({
    ggplot(data.frame(r2 = sim()$varexp), aes(x = r2)) +
      geom_histogram(colour = "white", fill = "steelblue", bins = 20) +
      labs(x = "variance explained across simulations") + theme_bw()
  })

  output$varexp <- renderText({
    v <- sim()$varexp
    scale <- if (binary()) "liability scale" else "phenotype"
    sprintf("Variance explained by the genotypes (%s), mean over %d simulation(s): %.0f%%",
            scale, length(v), 100 * mean(v, na.rm = TRUE))
  })

  output$genos <- renderUI({
    s <- sim()$first
    N <- nrow(s$G)
    shown <- apply(s$G[c(1:5, N), , drop = FALSE], c(1, 2), as.character)
    shown <- rbind(shown[1:5, , drop = FALSE], rep("...", ncol(s$G)), shown[6, , drop = FALSE])
    x <- rbind(effect = round(s$beta, 2), maf = round(colMeans(s$G) / 2, 3), shown)
    colnames(x) <- paste0("SNP", seq_len(ncol(x)))
    rownames(x) <- c("effect", "maf", paste0("ind_", 1:5), "ind_...", paste0("ind_", N))
    HTML(as.character(
      x %>% knitr::kable("html") %>%
        kable_styling("striped", full_width = TRUE) %>%
        row_spec(c(1, 2), background = "lightblue")
    ))
  })

  output$cli <- renderText(cli_command())
  output$config <- renderText(config_json(params()))
  output$download_config <- downloadHandler(
    filename = function() "phemulator_config.json",
    content = function(file) writeLines(config_json(params()), file)
  )
}

shinyApp(ui = ui, server = server)
