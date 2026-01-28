shinyServer(function(input, output, session) {
  session$userData$result_table <- list()
  session$userData$ref_data <- list()
  session$userData$vocabulary <- list()
  session$userData$selected_topic <- list()
  session$userData$compared_topic <- list()
  session$userData$selected_word <- list()
  session$userData$analysis_steps <- list()
  session$userData$analysis_steps_current <- character(0)
  scatter_df <- reactiveVal(NULL)
  hybrid_word <- reactiveVal(NULL)
  active_result <- reactiveVal(NULL)
  active_result_name <- reactiveVal(NULL)
  last_run_status <- reactiveVal("No runs yet.")
  
  update_results <- function(result_name,
                             result_table,
                             ref_data, 
                             vocabulary,
                             selected_topic,
                             compared_topic,
                             selected_word,
                             analysis_steps){
    result_name <- trimws(result_name)
    if(result_name != "") {
      session$userData$result_table[[result_name]] <- result_table
      session$userData$ref_data[[result_name]] <- ref_data
      session$userData$vocabulary[[result_name]] <- vocabulary
      session$userData$selected_topic[[result_name]] <- selected_topic
      session$userData$compared_topic[[result_name]] <- compared_topic
      session$userData$selected_word[[result_name]] <- selected_word
      session$userData$analysis_steps[[result_name]] <- analysis_steps
      
      updateSelectizeInput(session = session, 
                           inputId = "result_list", 
                           selected = result_name,
                           choices = sort(names(session$userData$result_table)))
    }
  }
  clear_results <- function() {
    session$userData$result_table <- list()
    session$userData$ref_data <- list()
    session$userData$vocabulary <- list()
    session$userData$selected_topic <- list()
    session$userData$compared_topic <- list()
    session$userData$selected_word <- list()
    session$userData$analysis_steps <- list()
    updateSelectizeInput(session = session, 
                         inputId = "result_list", 
                         selected = NULL, 
                         choices = character(0))
  }
  reset_inputs <- function() {
    clear_results()
    updateRadioButtons(session, "ref_data", selected = "hg38")
    updateNumericInput(session, "vocabulary", value = 2000)
    updateNumericInput(session, "selected_topic", value = 1)
    updateNumericInput(session, "compared_topic", value = 2)
    updateSliderInput(session, "lambda", value = 0.1)
    updateTextInput(session, "result_name", value = "")
    updateSelectizeInput(session, "result_list", selected = NULL, choices = character(0))
    updateSelectInput(session, "selected_word", choices = character(0))
    updateCheckboxGroupInput(session, "analysis_steps", selected = analysis_default_ids)
  }
  get_active_result_name <- function() {
    result_name <- input$result_list
    if (is.null(result_name) || result_name == "") {
      result_name <- session$userData$last_result_name
    }
    result_name
  }
  observeEvent(input$analysis_steps, {
    steps <- input$analysis_steps
    if (is.null(steps)) {
      steps <- character(0)
    }
    session$userData$analysis_steps_current <- steps
  }, ignoreNULL = FALSE)
  compute_and_store_result <- function() {
    result_name <- trimws(input$result_name)
    if (result_name == "") {
      return(invisible(NULL))
    }
    ref_data <- input$ref_data
    if (is.null(ref_data) || ref_data == "") {
      ref_data <- "hg38"
    }
    vocabulary <- input$vocabulary
    selected_topic <- input$selected_topic
    lambda <- input$lambda
    compared_topic <- input$compared_topic
    selected_word <- input$selected_word
    analysis_steps <- session$userData$analysis_steps_current
    if (is.null(analysis_steps)) {
      analysis_steps <- input$analysis_steps
    }
    if (is.null(analysis_steps)) {
      analysis_steps <- character(0)
    }
    motif_threshold <- input$motif_threshold
    if (is.null(motif_threshold)) {
      motif_threshold <- 70
    }
    analysis_steps_key <- paste(sort(analysis_steps), collapse = "|")
    if (analysis_steps_key == "") {
      analysis_steps_key <- "none"
    }
    analysis_steps_key <- paste0(analysis_steps_key, "_M", motif_threshold)
    message("analysis_steps: ", paste(analysis_steps, collapse = ","))
    message("analysis_steps_key: ", analysis_steps_key)
    options(epiconfig.analysis_steps = analysis_steps)
    result_table <- shiny::withProgress(message = "Running analysis", value = 0, {
      options(epiconfig.progress = function(message, value) {
        shiny::setProgress(message = message, value = value)
      })
      options(epiconfig.motif_threshold = motif_threshold)
      on.exit(options(epiconfig.progress = NULL), add = TRUE)
      mmn(ref_data, vocabulary, selected_topic, lambda, analysis_steps_key, analysis_steps)
    })
    update_results(result_name, 
                   result_table,
                   ref_data,
                   vocabulary,
                   selected_topic,
                   compared_topic,
                   selected_word,
                   analysis_steps)
    session$userData$last_result_name <- result_name
    status <- paste0(
      "Topic ", selected_topic,
      " | Vocab ", vocabulary,
      " | Lambda ", lambda,
      " | Motif ", motif_threshold,
      " | ", format(Sys.time(), "%Y-%m-%d %H:%M")
    )
    last_run_status(status)
    active_result_name(result_name)
    active_result(result_table)
    process_analysis(result_name)
    invisible(result_table)
  }
  process_analysis <- function(result_name = NULL) {
    if (is.null(result_name) || result_name == "") {
      result_name <- get_active_result_name()
    }
    if(!is.null(result_name) && result_name != "") {
      input_to_process <- session$userData$result_table[[result_name]]
      req(input_to_process)
      active_result_name(result_name)
      active_result(input_to_process)
      selected_topic <- session$userData$selected_topic[[result_name]] 
      analysis_steps <- session$userData$analysis_steps[[result_name]]
      if (is.null(analysis_steps)) {
        analysis_steps <- character(0)
      }
      
      
      filename = function() {
        paste("Topic-", selected_topic, "great_table-", Sys.Date(), ".pdf", sep = "")
      }
      
      # GREAT Table
      output$great_table <- renderDataTable({
        if (!"great" %in% analysis_steps) {
          return(NULL)
        }
        req(input_to_process$great)
        data.frame('Term Name' = input_to_process$great[,'name'], 'Binom Raw P-Value' = as.numeric(unlist(input_to_process$great[,'Binom_Raw_PValue'])))},
        caption = htmltools::tags$caption( style = 'caption-side: top; text-align: center; color:black;  font-size:200% ;','Genomic Regions Enrichment of Annotations Tool- GREAT'),  extensions = 'Buttons',
        options = list(
          lengthMenu = list(c(10, 20, -1), c('10', '20', 'All')),
          pageLength = 10,
          "dom" = 'T<"clearv">lBfrtip',
          buttons = list('copy', 'csv', 'excel', 'pdf', 'print')) 
      )
      
      output$download_great_dotplot <- downloadHandler(
        filename = function() {
          # Ensure the file ends with '.pdf'
          paste("Topic-", selected_topic, "great_table-", Sys.Date(), ".pdf", sep = "")
        },
        content = function(file) {
          if (!"great" %in% analysis_steps) {
            return(invisible(NULL))
          }
          req(input_to_process$great)
          # Create a temporary file to save the plot
          pdf(file, width = 20, height = 8)#, width = 4000, height = 1600, res = 300)# Increase resolution for better quality
          plot <- build_great_dotplot(input_to_process, selected_topic)
          print(plot)
          
          # Close the PDF device (saving the plot)
          dev.off()
        },
        contentType = "image/pdf"  # Explicitly set the MIME type for PDF
      )
      
      output$go_table <- renderDataTable({
        if (!"go" %in% analysis_steps) {
          return(NULL)
        }
        req(input_to_process$go)
        data.frame('Term Name' = input_to_process$go[['Term']], 'Classic Fisher' = as.numeric(unlist(input_to_process$go[['classicFisher']])))},
        caption = htmltools::tags$caption( style = 'caption-side: top; text-align: center; color:black;  font-size:200% ;','Gene Ontology- GO (BP)'),
        extensions = 'Buttons',
        options = list(
          lengthMenu = list(c(10, 20, -1), c('10', '20', 'All')),
          pageLength = 10,
          "dom" = 'T<"clearv">lBfrtip',
          buttons = list('copy', 'csv', 'excel', 'pdf', 'print'))
      )
      
      # Download GO Dot Plot as Figure (Top 10 rows)
      output$download_go_dotplot <- downloadHandler(
        filename = function() {
          paste("Topic-", selected_topic, "go_dotplot-", Sys.Date(), ".pdf", sep = "")
        },
        content = function(file) {
          if (!"go" %in% analysis_steps) {
            return(invisible(NULL))
          }
          req(input_to_process$go)
          pdf(file, width = 20, height = 8)#, width = 4600, height = 1600, res = 300)# Increase resolution
          plot <- build_go_dotplot(input_to_process, selected_topic)
          print(plot)
          
          # Close the PDF device (saving the plot)
          dev.off()
        },
        contentType = "image/pdf"  # Explicitly set the MIME type
      )
      
      output$table <- renderDataTable(
        data.frame('Top words' = rownames(input_to_process$top_words),
                   'Topic values' = input_to_process$top_words),
        rownames = FALSE,
        caption = htmltools::tags$caption(
          style = 'caption-side: top; text-align: center; color:black;  font-size:200%;',
          'Top words'),
        extensions = 'Buttons',
        options = list(
          lengthMenu = list(c(5, 10, -1), c('5', '10', 'All')),
          pageLength = 6,
          "dom" = 'T<"clearv">lBfrtip',
          buttons = list('copy', 'csv', 'excel', 'pdf', 'print'),
          order = list(list(1, 'desc'))  # Sort by second column (Topic values), descending
        )
      )
      
      output$download_top_words_table <- downloadHandler(
        filename = function() {
          paste("Topic-", selected_topic, "top_words_table-", Sys.Date(), ".pdf", sep = "")
        },
        content = function(file) {
          pdf(file, width =5, height = 3)  # Set dimensions for proper visualization
          plot <- build_top_words_barplot(input_to_process)
          print(plot)
          
          dev.off()  # Close the device to save the PDF
        },
        contentType = "application/pdf"  # Correct MIME type for PDF
      )
      
      output$boxplot <- renderPlot({
        build_boxplot_plot(input_to_process, selected_topic)
      })
      
      output$umap_cell_type <- renderPlot({
        build_umap_cell_type_plot(input_to_process)
      })
      
      
      output$motif_plots <- renderPlot({
        if (!"motif" %in% analysis_steps) {
          return(NULL)
        }
        req(input_to_process$motifs, input_to_process$topMotifs)
        bm_all    <- input_to_process$motifs
        topMotifs <- input_to_process$topMotifs
        
        validate(
          need(length(topMotifs) > 0, "No enriched motifs found for plotting."))
        A <- plotMatchPos(bm_all[topMotifs], binwidth = 10, se = FALSE) +
          guides(color = guide_legend(ncol = 1),
                 fill = guide_legend(ncol = 1)) +
          theme(legend.position = "right",
                legend.text = element_text(size = 9),
                legend.title = element_text(size = 9),
                legend.key.height = unit(0.4, "cm"))  # keep legend in A
        
        B <- plotMatchPos(bm_all[topMotifs], binwidth = 10, geom = "col", use_totals = TRUE) +
          geom_smooth(method = "loess", formula = y ~ x, se = FALSE, show.legend = FALSE) +
          facet_wrap(~name) +
          theme(legend.position = "none")  # keep legend here
        
        (A | B) +
          plot_annotation(tag_levels = "A") +
          plot_layout(guides = "keep", widths = c(1.2, 1)) &
          theme(strip.text = element_text(size = 10))
        
      })
      
      
      # Download Handlers for Plots
      
      output$download_motif_plots <- downloadHandler(
        filename = function() {
          paste("Topic-", selected_topic, "motif_plot-", Sys.Date(), ".pdf", sep = "")
        },
        content = function(file) {
          if (!"motif" %in% analysis_steps) {
            return(invisible(NULL))
          }
          req(input_to_process$motifs)
          pdf(file)#, width = 800, height = 600)
          bm_all <- input_to_process$motifs
          res_pos <- testMotifPos(bm_all, mc.cores = cores)
          topMotifs <- res_pos |>
            subset(p <0.05) |>
            rownames()
          
          A <- plotMatchPos(bm_all[topMotifs], binwidth = 10, se = FALSE) +
            guides(color = guide_legend(ncol = 1),
                   fill = guide_legend(ncol = 1)) +
            theme(legend.position = "right",
                  legend.text = element_text(size = 9),
                  legend.title = element_text(size = 9),
                  legend.key.height = unit(0.4, "cm"))  # keep legend in A
          
          B <- plotMatchPos(bm_all[topMotifs], binwidth = 10, geom = "col", use_totals = TRUE) +
            geom_smooth(method = "loess", formula = y ~ x, se = FALSE, show.legend = FALSE) +
            facet_wrap(~name) +
            theme(legend.position = "none")  # keep legend here
          
          plot <- (A | B) +
            plot_annotation(tag_levels = "A") +
            plot_layout(guides = "keep", widths = c(1.2, 1)) &
            theme(strip.text = element_text(size = 10))
          
          print(plot)
          dev.off()
        }
      )
      
      output$download_umap_cell_type <- downloadHandler(
        filename = function() {
          paste("Topic-", selected_topic, "umap_cell_type-", Sys.Date(), ".pdf", sep = "")
        },
        content = function(file) {
          pdf(file, width = 14, height = 10)
          plot <- build_umap_cell_type_plot(input_to_process)
          print(plot)
          dev.off()
        }
      )
      
      output$download_boxplot <- downloadHandler(
        filename = function() {
          paste("Topic-", selected_topic, "boxplot-", Sys.Date(), ".pdf", sep = "")
        },
        content = function(file) {
          pdf(file)#, width = 800, height = 600)
          plot <- build_boxplot_plot(input_to_process, selected_topic)
          print(plot)
          dev.off()
        }
      )
      
      output$pieplot <- renderPlot({
        build_pieplot(input_to_process, selected_topic)
      })
      
      output$download_pieplot <- downloadHandler(
        filename = function() {
          paste("Topic-", selected_topic, "barplot-", Sys.Date(), ".pdf", sep = "")
        },
        content = function(file) {
          pdf(file, width = 5.5, height = 3.5)
          plot <- build_pieplot_download(input_to_process, selected_topic)
          print(plot)
          dev.off()
          
          
        }
      )
      
      output$umap_topic <- renderPlot({
        build_umap_topic_plot(input_to_process, selected_topic)
      })
      
      output$download_umap_topic <- downloadHandler(
        filename = function() {
          paste("Topic-", selected_topic, "umap_topic-", Sys.Date(), ".pdf", sep = "")
        },
        content = function(file) {
          pdf(file)#, width = 800, height = 600)
          plot <- build_umap_topic_plot(input_to_process, selected_topic)
          print(plot)
          dev.off()
          
        }
      )
      
      output$ccre_overlap_table <- renderPlot({
        if (!"ccre" %in% analysis_steps) {
          return(NULL)
        }
        req(input_to_process$ccre_overlap)
        build_ccre_overlap_plot(input_to_process, selected_topic)
        
        
      })
      
      output$download_ccre_overlap_table <- downloadHandler(
        filename = function() {
          paste("Topic-", selected_topic, "ccre_overlap-", Sys.Date(), ".pdf", sep = "")
        },
        content = function(file) {
          if (!"ccre" %in% analysis_steps) {
            return(invisible(NULL))
          }
          req(input_to_process$ccre_overlap)
          pdf(file)#, width = 800, height = 600)
          plot <- build_ccre_overlap_plot(input_to_process, selected_topic)
          print(plot)
          dev.off()
        })
      
      output$topic_heatmap <- renderPlot({
        req(input_to_process$documents_topics, input_to_process$cell_ids)
        build_topic_heatmap(input_to_process, use_raster = TRUE)
      })
      
      output$download_heatmap <- downloadHandler(
        filename = function() {
          paste("heatmap-", Sys.Date(), ".pdf", sep = "")
        },
        content = function(file) {
          pdf(file)#, width = 800, height = 600)
          req(input_to_process$documents_topics, input_to_process$cell_ids)
          plot <- build_topic_heatmap(input_to_process, use_raster = FALSE)
          print(plot)
          dev.off()
        }
      )
      
    }
    
  }
  output$selected_word <- renderUI({
    input_to_process <- active_result()
    req(input_to_process)
    hybrid_expression <- input_to_process$hybrid_expression
    if (is.null(hybrid_expression) || nrow(hybrid_expression) == 0) {
      return(NULL)
    }
    selectInput("selected_word", "Select hybrid word", choices = as.character(rownames(hybrid_expression)))
  })

  
  output$scatter_plot <- renderPlot({
    df_scatter_plot <- scatter_df()
    req(df_scatter_plot)
    result_name <- active_result_name()
    req(result_name)
    selected_topic <- session$userData$selected_topic[[result_name]]
    compared_topic <- input$compared_topic
    build_scatter_plot(df_scatter_plot, selected_topic, compared_topic)
  })
  
  output$download_scatter_plot <- downloadHandler(
    filename = function() {
      result_name <- active_result_name()
      selected_topic <- session$userData$selected_topic[[result_name]]
      paste("Topic-", selected_topic, "scatterplot_correlation-", Sys.Date(), ".pdf", sep = "")
    },
    content = function(file) {
      pdf(file)#, width = 1200, height = 800, res = 150) # Increase resolution
      df_scatter_plot <- scatter_df()
      req(df_scatter_plot)
      result_name <- active_result_name()
      req(result_name)
      selected_topic <- session$userData$selected_topic[[result_name]]
      compared_topic <- input$compared_topic
      
      if (nrow(df_scatter_plot) == 0) {
        stop("The data frame is empty.")
      }
      
      print(
        build_scatter_plot(df_scatter_plot, selected_topic, compared_topic)
      )
      dev.off()
    },
    contentType = "image/pdf"
  )
  
  output$hybrid_umap <- renderPlot({
    selected_word <- hybrid_word()
    req(selected_word)
    input_to_process <- active_result()
    req(input_to_process)
    build_hybrid_umap_plot(input_to_process, selected_word)
  }) 
  
  output$download_umap_hybrid <- downloadHandler(
    filename = function() {
      result_name <- active_result_name()
      selected_topic <- session$userData$selected_topic[[result_name]]
      paste("Topic-", selected_topic, "umap_hybrid-", Sys.Date(), ".pdf", sep = "") }, 
    content = function(file) { 
      pdf(file) 
      selected_word <- hybrid_word()
      input_to_process <- active_result()
      req(input_to_process)
      plot <- build_hybrid_umap_plot(input_to_process, selected_word)
      print(plot)
      dev.off()
    }
  )
  
  output$last_run_status <- renderText({
    last_run_status()
  })
  
  blocked_processing <- function(process) {
    showModal(modalDialog(
      wellPanel(
        icon("spinner", lib = "font-awesome", class = "fa-spin fa-5x", verify_fa = FALSE), 
        HTML("<br>"),
        h2("Processing ..."), style = "color:#428bca; text-align:center;"),
      easyClose = FALSE, 
      footer = NULL,
      title = NULL
    ))
    process()
    removeModal()
  }
  observeEvent(input$result_list, {
    result_name <- get_active_result_name()
    if (!is.null(result_name) && result_name != "") {
      active_result_name(result_name)
      active_result(session$userData$result_table[[result_name]])
    }
    process_analysis(result_name)
  })
  observeEvent(input$clear_list, reset_inputs)
  observeEvent(input$add_to_list, blocked_processing(compute_and_store_result))
  observeEvent(input$compare_topics, {
    result_name <- get_active_result_name()
    req(result_name)
    input_to_process <- session$userData$result_table[[result_name]]
    req(input_to_process)
    selected_topic <- session$userData$selected_topic[[result_name]]
    compared_topic <- input$compared_topic
    df_scatter_plot <- data.frame(
      topic_selected = as.numeric(input_to_process$documents_topics[selected_topic, ]),
      topic_compared = as.numeric(input_to_process$documents_topics[compared_topic, ]),
      cell_groups = as.character(as.factor(input_to_process$cell_ids[, 2]))
    )
    scatter_df(df_scatter_plot)
  })
  observeEvent(input$show_hybrid, {
    hybrid_word(input$selected_word)
  })
  observeEvent(input$preset, {
    if (is.null(input$preset)) {
      return()
    }
    if (input$preset == "broad") {
      updateNumericInput(session, "vocabulary", value = 2000)
      updateSliderInput(session, "lambda", value = 1.0)
    } else {
      updateNumericInput(session, "vocabulary", value = 2000)
      updateSliderInput(session, "lambda", value = 0.1)
    }
  })
  observeEvent(list(input$selected_topic, input$vocabulary, input$lambda, input$motif_threshold), {
    if (is.null(input$selected_topic) || is.null(input$vocabulary) || is.null(input$lambda)) {
      return()
    }
    motif_threshold <- input$motif_threshold
    if (is.null(motif_threshold)) {
      motif_threshold <- 70
    }
    auto_name <- paste0("T", input$selected_topic, "_V", input$vocabulary, "_L", input$lambda, "_M", motif_threshold)
    updateTextInput(session, "result_name", value = auto_name)
  })
  observeEvent(input$main_tabs, {
    if (is.null(input$selected_topic) || is.null(input$vocabulary) || is.null(input$lambda)) {
      return()
    }
    motif_threshold <- input$motif_threshold
    if (is.null(motif_threshold)) {
      motif_threshold <- 70
    }
    auto_name <- paste0("T", input$selected_topic, "_V", input$vocabulary, "_L", input$lambda, "_M", motif_threshold)
    updateTextInput(session, "result_name", value = auto_name)
  })
  observeEvent(session$onFlushed, {
    if (is.null(input$result_list) || input$result_list == "") {
      blocked_processing(compute_and_store_result)
    }
  }, once = TRUE)
})
