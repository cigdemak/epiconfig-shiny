fluidPage(
  shiny::tags$head(
    shiny::tags$style(HTML("
      @import url('https://fonts.googleapis.com/css2?family=Fraunces:wght@400;600&family=IBM+Plex+Sans:wght@400;500;600&display=swap');
      :root {
        --bg: #f5f2ec;
        --card: #ffffff;
        --ink: #1a1a16;
        --muted: #6a6257;
        --accent: #0d6a5c;
        --accent-2: #d16a3a;
        --border: #e3dbcf;
        --shadow: 0 12px 30px rgba(20, 18, 12, 0.08);
      }
      body {
        background: radial-gradient(1100px 700px at 10% -10%, #efe6d8 0%, var(--bg) 45%, #f8f5ef 100%);
        color: var(--ink);
        font-family: 'IBM Plex Sans', 'Segoe UI', sans-serif;
      }
      .navbar {
        background: transparent;
        border: 0;
      }
      .navbar-default .navbar-brand {
        font-family: 'Fraunces', serif;
        font-weight: 600;
        letter-spacing: 0.4px;
        color: var(--ink);
      }
      .app-shell {
        padding: 14px 18px 28px;
        max-width: 1400px;
        margin: 0 auto;
      }
      .controls-card, .panel-card {
        background: var(--card);
        border: 1px solid var(--border);
        border-radius: 14px;
        box-shadow: var(--shadow);
        padding: 12px 14px;
      }
      .panel-card {
        margin-bottom: 14px;
      }
      .controls-card .form-group {
        margin-bottom: 8px;
      }
      .controls-card .selectize-control {
        margin-top: 2px;
      }
      .controls-card .btn {
        width: 100%;
      }
      .analysis-card {
        min-height: 360px;
      }
      .analysis-card--tall {
        min-height: 520px;
      }
      .status-line {
        font-size: 13px;
        color: var(--muted);
        margin-top: 4px;
      }
      .section-title {
        font-family: 'Fraunces', serif;
        font-size: 18px;
        letter-spacing: 0.2px;
        margin: 4px 0 10px;
        color: var(--ink);
      }
      .btn-default, .btn {
        border-radius: 10px;
        border-color: var(--border);
      }
      .btn-primary {
        background: var(--accent);
        border-color: var(--accent);
      }
      .btn-primary:hover {
        background: #0a5d43;
        border-color: #0a5d43;
      }
      .btn-success, .btn-info {
        background: #ffffff;
        border-color: var(--border);
        color: var(--ink);
      }
      .btn-success:hover, .btn-info:hover {
        background: #f1ece4;
        border-color: var(--border);
        color: var(--ink);
      }
      .control-label {
        color: var(--muted);
        font-weight: 600;
      }
      .panel-card > .section-title {
        margin-top: 0;
      }
      @keyframes fadeInUp {
        from { opacity: 0; transform: translateY(12px); }
        to { opacity: 1; transform: translateY(0); }
      }
      .panel-card, .controls-card {
        animation: fadeInUp 0.4s ease-out;
      }
    "))
  ),
  navbarPage("EpiConfig", id = "main_tabs",
             header = shiny::tags$div(class = "app-shell",
                                      fluidRow(
                                        column(12,
                                               shiny::tags$div(class = "controls-card",
                                                               shiny::tags$div(class = "section-title", "Controls"),
                                                               fluidRow(
                                                                 column(2, selectInput("preset", "Preset", choices = c("Specific (2000, 0.1)" = "specific",
                                                                                                                     "Broad (2000, 1.0)" = "broad"),
                                                                                       selected = "specific")),
                                                                 column(2, numericInput("vocabulary", "Top number of words", value = 2000)),
                                                                 column(2, numericInput("selected_topic", "Topic", value = 1)),
                                                                 column(2, sliderInput("lambda", "Lambda", min = 0, max = 1, value = 0.1, step = 0.1)),
                                                                 column(3, textInput("result_name", "Result Name:", value = "T1_V2000_L0.1_M70", placeholder = "START HERE, type and hit Run below!")),
                                                                 column(1, actionButton("add_to_list", "Run", class = "btn-primary")),
                                                                 column(2, selectizeInput("result_list", "Result List", choices = NULL, selected = NULL, options = list(maxItems = 1)))
                                                               )
                                                               ,
                                                               shiny::tags$div(class = "section-title", "Last run"),
                                                               shiny::tags$div(class = "status-line", textOutput("last_run_status"))
                                               )
                                        )
                                      )
             ),
             tabPanel(
               "Topic exploration", 
               icon = icon("cog", lib = "glyphicon"), 
               shiny::tags$div(class = "app-shell",
                            fluidRow(
                              column(6, shiny::tags$div(class = "panel-card", plotOutput("umap_cell_type", height = 420), downloadButton("download_umap_cell_type", "Download UMAP Cell Type"))),
                              column(6, shiny::tags$div(class = "panel-card", plotOutput("topic_heatmap", height = 420), downloadButton("download_heatmap", "Download Heatmap")))
                            ),
                            fluidRow(
                              column(6, shiny::tags$div(class = "panel-card", plotOutput("umap_topic", height = 420), downloadButton("download_umap_topic", "Download UMAP Topic"))),
                              column(6, shiny::tags$div(class = "panel-card", plotOutput("boxplot", height = 420), downloadButton("download_boxplot", "Download Boxplot")))
                            ),
                            fluidRow(
                              column(6, shiny::tags$div(class = "panel-card", plotOutput("pieplot", height = 420), downloadButton("download_pieplot", "Download Barplot"))),
                              column(6, shiny::tags$div(class = "panel-card", style = "height: 420px; overflow: auto;",
                                                       dataTableOutput("table"),
                                                       downloadButton("download_top_words_table", "Download Top Words Table as Figure")))
                            ),
                            fluidRow(
                              column(6, shiny::tags$div(class = "panel-card",
                                            shiny::tags$div(class = "section-title", "Topic correlation"),
                                            numericInput("compared_topic", "Correlations with Topic", value = 2),
                                            plotOutput("scatter_plot", height = 420),
                                            downloadButton("download_scatter_plot", "Download Scatter Plot"),
                                            actionButton("compare_topics", "Correlate"))),
                              column(6, shiny::tags$div(class = "panel-card",
                                            shiny::tags$div(class = "section-title", "Hybrid word"),
                                            uiOutput("selected_word"),
                                            plotOutput("hybrid_umap", height = 420),
                                            actionButton("show_hybrid", "Show hybrid word distribution"),
                                            downloadButton("download_umap_hybrid", "Download UMAP Gene-Peak Pair")))
                            )
               )
             ),
             tabPanel(
               "Downstream analysis",
               icon = icon("flask", lib = "glyphicon"),
               shiny::tags$div(class = "app-shell",
                   fluidRow(
                     column(3,
                            shiny::tags$div(class = "controls-card",
                                shiny::tags$div(class = "section-title", "Analyses"),
                                checkboxGroupInput("analysis_steps", "Run analyses:", 
                                                   choices = analysis_choices,
                                                   selected = character(0))
                            )
                     ),
                     column(3,
                            shiny::tags$div(class = "controls-card",
                                shiny::tags$div(class = "section-title", "Motif threshold"),
                                sliderInput("motif_threshold", "Motif score threshold", min = 60, max = 90, value = 70, step = 5)
                            )
                     )
                   ),
                   fluidRow(
                     column(12,
                            shiny::tags$div(class = "section-title", "Enrichment & motif"),
                            fluidRow(
                              column(6,
                                     conditionalPanel(
                                      "input.analysis_steps && input.analysis_steps.indexOf('motif') > -1",
                                       shiny::tags$div(class = "panel-card analysis-card analysis-card--tall",
                                                       shiny::tags$div(class = "section-title", "Motif analysis"),
                                                       plotOutput("motif_plots", height = 520),
                                                       downloadButton("download_motif_plots", "Download Motif Plots"))
                                     )
                              ),
                              column(6,
                                     conditionalPanel(
                                       "input.analysis_steps && input.analysis_steps.indexOf('ccre') > -1",
                                       shiny::tags$div(class = "panel-card analysis-card analysis-card--tall",
                                                       shiny::tags$div(class = "section-title", "cCRE overlap"),
                                                       plotOutput("ccre_overlap_table", height = 520),
                                                       downloadButton("download_ccre_overlap_table", "Download CCRE Overlap"))
                                     )
                              )
                            ),
                            fluidRow(
                              column(6,
                                     conditionalPanel(
                                       "input.analysis_steps && input.analysis_steps.indexOf('go') > -1",
                                       shiny::tags$div(class = "panel-card analysis-card",
                                                       shiny::tags$div(class = "section-title", "GO"),
                                                       dataTableOutput("go_table"),
                                                       downloadButton("download_go_dotplot", "Download GO Table as Figure"))
                                     )
                              ),
                              column(6,
                                     conditionalPanel(
                                       "input.analysis_steps && input.analysis_steps.indexOf('great') > -1",
                                       shiny::tags$div(class = "panel-card analysis-card",
                                                       shiny::tags$div(class = "section-title", "GREAT"),
                                                       dataTableOutput("great_table"),
                                                       downloadButton("download_great_dotplot", "Download GREAT Table as Figure"))
                                     )
                              )
                            )
                     )
                   )
               )
             ),
             tabPanel('About', icon = icon("info-circle"),
                      fluidRow(column(width = 12, box(title = "EpiConfig: Multimodal topic modeling for single-cell multiomics", width = NULL,  solidHeader = TRUE, status = "success", 'This website presents visualization and enrichment analysis on multimodal EpiConfig topics. This project is funded by Cancer Early Detection Advanced Research (CEDAR) Center ...'),
                                      box(title = "Oregon Health & Science University", width = NULL, solidHeader = TRUE, status = "danger",
                                          infoBox("CIGDEM AK", "PhD", href = "mailto:ak@ohsu.edu", subtitle = "Design & Implementation", icon = icon("user"), width = 4, color = "aqua", fill = TRUE),
                                          infoBox("Nicole Szczepanski, Aaron Doe, Alex Chitsazan, and Galip Gurkan Yardimci", subtitle = "Co-authors", icon = icon("users"), width = 8, color = "aqua", fill = TRUE)
                                      )
                      ))
             )
  )
)
