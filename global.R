##################################
# GLOBAL SETTINGS & OPTIONS
##################################

options(
  repos = c(CRAN = "https://cloud.r-project.org", BiocManager::repositories()),
  shiny.maxRequestSize = 200 * 1024^2,
  rsconnect.max.bundle.size = 5368709120
)


if (.Platform$OS.type == "windows") {
  options(repos = c(getOption("repos"), CRANextra = "http://www.stats.ox.ac.uk/pub/RWin"))
}

print(getOption("repos"))  # Debug check

##################################
# LIBRARIES
##################################

# Core
library(shiny)
library(shinydashboard)
library(DT)
library(lattice)
library(scales)
library(readr)
library(Matrix)
library(text2vec)
library(memoise)
library(yaml)

# Bioinformatics
library(BSgenome.Hsapiens.UCSC.hg38)
library(motifmatchr)
library(parallel)

# Data manipulation
library(dplyr)
library(stringr)

# Visualization
library(ComplexHeatmap)
library(circlize)
library(motifTestR)
library(ggplot2)
library(patchwork)
library(universalmotif)
theme_set(theme_bw())
# Parallel backend that plays nicely with Shiny
cores <- 1
parallel_cores <- max(1, min(3, parallel::detectCores(logical = TRUE)))
`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}


## Not run
library(MotifDb)
ex_pfm <- MotifDb |>
  subset(organism == "Hsapiens") |>
  query("HOCOMOCOv11-core-A") |>
  as.list() 
names(ex_pfm) <- gsub(".+HOCOMOCOv11-core-A-(.+)_.+", "\\1", names(ex_pfm))


##################################
# DATA & COLOR SCHEME
##################################

config <- if (file.exists("./config.yaml")) {
  yaml::read_yaml("./config.yaml")
} else {
  yaml::read_yaml("./config.example.yaml")
}

ref_data <- config$ref_data
if (is.null(ref_data) || ref_data == "") {
  ref_data <- "hg38"
}

color_scheme_path <- config$color_scheme

if (is.null(color_scheme_path) || color_scheme_path == "") {
  color_scheme_path <- "./data/pbmc_color_scheme.csv"
}


colors_cfg <- config$colors
if (!is.null(colors_cfg)) {
  color_scheme <- data.frame(
    cell_type = names(colors_cfg),
    color_code = unlist(colors_cfg),
    stringsAsFactors = FALSE
  )
} else {
  if (file.exists(color_scheme_path)) {
    color_scheme <- read_csv(color_scheme_path)
  } else {
    color_scheme <- NULL
  }
}

aliases_cfg <- config$aliases
if (!is.null(aliases_cfg)) {
  alias_df <- data.frame(
    cell_type = names(aliases_cfg),
    target = unlist(aliases_cfg),
    stringsAsFactors = FALSE
  )
  alias_df$color_code <- color_scheme$color_code[match(alias_df$target, color_scheme$cell_type)]
  missing_alias <- is.na(alias_df$color_code)
  if (any(missing_alias)) {
    warning("Missing colors for aliases: ", paste(alias_df$cell_type[missing_alias], collapse = ", "))
  }
  alias_colors <- alias_df[!missing_alias, c("cell_type", "color_code")]
  color_scheme <- rbind(color_scheme, alias_colors)
}
if (is.null(aliases_cfg)) {
  stop("config.yaml must define aliases.")
}

if (!is.null(color_scheme)) {
  color_scheme <- color_scheme[!duplicated(color_scheme$cell_type), , drop = FALSE]
}

labels_cfg <- config$labels
if (!is.null(labels_cfg)) {
  label_map <- unlist(labels_cfg)
} else {
  label_map <- NULL
}

ccre_labels_cfg <- config$ccre_labels
if (!is.null(ccre_labels_cfg)) {
  ccre_label_map <- unlist(ccre_labels_cfg)
} else {
  ccre_label_map <- setNames(unlist(aliases_cfg), names(aliases_cfg))
}

analysis_registry <- list(
  motif = list(id = "motif", label = "Motif analysis"),
  go = list(id = "go", label = "GO"),
  great = list(id = "great", label = "GREAT"),
  ccre = list(id = "ccre", label = "cCRE overlap")
)
analysis_choices <- setNames(
  vapply(analysis_registry, function(entry) entry$id, character(1)),
  vapply(analysis_registry, function(entry) entry$label, character(1))
)
analysis_default_ids <- vapply(analysis_registry, function(entry) entry$id, character(1))
##################################
# LOAD MODELS & METADATA
##################################

path_to_model <- config$paths$model
if (is.null(path_to_model) || path_to_model == "") {
  path_to_model <- "./data/lda_topics.rds"
}
path_to_model_fit <- config$paths$model_fit
if (is.null(path_to_model_fit) || path_to_model_fit == "") {
  path_to_model_fit <- "./data/model_topics.rds"
}
path_to_cellmeta <- config$paths$cellmeta
if (is.null(path_to_cellmeta) || path_to_cellmeta == "") {
  path_to_cellmeta <- "./data/cell_metadata.tsv"
}
path_to_umap <- config$paths$umap
if (is.null(path_to_umap) || path_to_umap == "") {
  path_to_umap <- "./data/UMAPcoordinates.tsv"
}
path_to_vocab <- config$paths$vocab
if (is.null(path_to_vocab) || path_to_vocab == "") {
  path_to_vocab <- "./data/vocab_matrix.rds"
}
path_to_ccre <- config$paths$ccre
if (is.null(path_to_ccre) || path_to_ccre == "") {
  path_to_ccre <- "./data_ccre"
}

selected_model <- readRDS(path_to_model)
model_fit <- readRDS(path_to_model_fit)
vocab <- readRDS(path_to_vocab)
cell_meta <- read.table(path_to_cellmeta, header = TRUE, sep = "\t")


# Extract word types
all_genes <- colnames(selected_model$topic_word_distribution)[!grepl("chr", colnames(selected_model$topic_word_distribution))]
all_regions <- colnames(selected_model$topic_word_distribution)[grepl("chr", colnames(selected_model$topic_word_distribution))]
all_hybrid <- colnames(selected_model$topic_word_distribution)[grepl("_ON", colnames(selected_model$topic_word_distribution))]

documents_topics <- model_fit$document_expects
umap_coords <- read.table(path_to_umap, header = TRUE, sep = "\t")
rownames(cell_meta) <- cell_meta$id
cell_ids_filtered <- cell_meta[intersect(cell_meta[,1], colnames(documents_topics)), ]

cell_types <- NULL
if (!is.null(cell_meta) && "cell_type" %in% colnames(cell_meta)) {
  cell_types <- sort(unique(as.character(cell_meta$cell_type)))
}
if (is.null(color_scheme) || nrow(color_scheme) == 0) {
  if (is.null(cell_types) || length(cell_types) == 0) {
    stop("No colors provided and no cell types found to build a palette.")
  }
  palette <- scales::hue_pal()(length(cell_types))
  color_scheme <- data.frame(
    cell_type = cell_types,
    color_code = palette,
    stringsAsFactors = FALSE
  )
}
color_scheme <- color_scheme[!duplicated(color_scheme$cell_type), , drop = FALSE]
color_map <- setNames(color_scheme$color_code, color_scheme$cell_type)

if (is.null(label_map)) {
  if (is.null(cell_types) || length(cell_types) == 0) {
    label_map <- setNames(color_scheme$cell_type, color_scheme$cell_type)
  } else {
    label_map <- setNames(cell_types, cell_types)
  }
}

##################################
# LOAD FUNCTIONS
##################################

source('./functions/go_for_shiny.R')
source('./functions/great_for_shiny.R')
source('./functions/ccre_overlap.R')
source('./functions/make_motif_table.R')
source('./functions/plot_helpers.R')

##################################
# CACHING & MOTIF BACKGROUND
##################################

cd <- cache_filesystem("./cache/")
ccre_ref <- NULL
if (dir.exists(path_to_ccre)) {
  ref_files <- list.files(path = path_to_ccre, full.names = TRUE)
  ccre_ref <- lapply(ref_files, fread, header = FALSE, select = c(1,2,3,10))
  names(ccre_ref) <- gsub("_.*", "", basename(ref_files))
}
if (is.null(ccre_label_map)) {
  stop("config.yaml must define ccre_labels or aliases.")
}

##################################
# FINAL TABLE WRAPPER (MEMOIZED)
##################################

go_cached <- memoise(go_function, cache = cd)
great_cached <- memoise(great_function, cache = cd)
motif_cached <- memoise(function(words, threshold_value) {
  make_motif_table(words = words, threshold_value = threshold_value)
}, cache = cd)
ccre_cached <- memoise(function(words) {
  run_ccre_overlap(words = words, ccre_path = path_to_ccre, ref_data_list = ccre_ref)
}, cache = cd)

final_result_tables <- function(ref_data, vocabulary, selected_topic, lambda, analysis_steps_key = "all", analysis_steps = analysis_default_ids) {
  progress_fn <- getOption("epiconfig.progress", NULL)
  step <- 0
  total_steps <- 2 + length(analysis_steps) + 1
  advance_progress <- function(message) {
    step <<- step + 1
    if (!is.null(progress_fn)) {
      progress_fn(message, min(1, step / total_steps))
    }
  }
  
  advance_progress("Calculating top words...")
  print('Calculating top words...')
  top_words_ldavis <- selected_model$get_top_words(
    n = as.numeric(vocabulary),
    topic_number = as.numeric(selected_topic),
    lambda = as.numeric(lambda)
  )
  
  top_words_table <- selected_model$topic_word_distribution[selected_topic, top_words_ldavis]
  top_words_table <- as.data.frame(x=top_words_table, row.names = top_words_ldavis)
  
  #documents_topics <- documents_topics[, intersect(cell_ids_filtered[,1], colnames(documents_topics))]
  #umap_coords <- umap_coords[rownames(umap_coords) %in% cell_ids_filtered[,1], ]
  
  advance_progress("Calculating topic composition...")
  print("Calculating topic composition...")
  atac_feat <- sum(str_detect(rownames(top_words_table), "chr") & !str_detect(rownames(top_words_table), "_ON")) / length(all_regions)
  hybrid_feat <- sum(str_detect(rownames(top_words_table), "_ON")) / length(all_hybrid)
  rna_feat <- sum(!str_detect(rownames(top_words_table), "chr")) / length(all_genes)
  topic_composition <- c(RNA = rna_feat, ATAC = atac_feat, HYBRID = hybrid_feat)
  print(topic_composition)
  
  run_parallel <- function(tasks) {
    safe_run <- function(fn) {
      tryCatch(fn(), error = function(e) {
        warning(e$message)
        NULL
      })
    }
    if (.Platform$OS.type == "windows") {
      results <- lapply(tasks, safe_run)
    } else {
      results <- parallel::mclapply(tasks, safe_run, mc.cores = min(length(tasks), parallel_cores))
    }
    names(results) <- names(tasks)
    results
  }
  
  use_parallel <- isTRUE(getOption("epiconfig.parallel", FALSE))
  analysis_steps <- analysis_steps %||% character(0)
  analysis_steps <- getOption("epiconfig.analysis_steps", analysis_steps)
  if (analysis_steps_key == "none") {
    analysis_steps <- character(0)
  }
  
  goResult_table <- NULL
  greatResult_table <- NULL
  motif_out <- NULL
  ccreResult_table <- NULL
  
  if (use_parallel) {
    tasks <- list()
    if ("go" %in% analysis_steps) {
      tasks$go <- function() go_function(words = rownames(top_words_table), method = 'hybrid', topic = selected_topic, background = all_genes)
    }
    if ("great" %in% analysis_steps) {
      tasks$great <- function() great_function(words = rownames(top_words_table), data = ref_data)
    }
    if ("motif" %in% analysis_steps) {
      tasks$motif <- function() make_motif_table(words = top_words_ldavis)
    }
    if (length(tasks) > 0) {
      print("Running GO/GREAT/motif in parallel...")
      parallel_results <- run_parallel(tasks)
      goResult_table <- parallel_results$go
      greatResult_table <- parallel_results$great
      motif_out <- parallel_results$motif
    }
  } else {
    if ("go" %in% analysis_steps) {
      advance_progress("Running GO analysis...")
      print("Running GO analysis...")
      goResult_table <- go_cached(words = rownames(top_words_table), method = 'hybrid', topic = selected_topic, background = all_genes)
    }
    if ("great" %in% analysis_steps) {
      advance_progress("Running GREAT analysis...")
      print("Running GREAT analysis...")
      greatResult_table <- great_cached(words = rownames(top_words_table), data = ref_data)
    }
    if ("motif" %in% analysis_steps) {
      advance_progress("Running motif enrichment...")
      print("Running motif enrichment...")
      motif_threshold <- getOption("epiconfig.motif_threshold", 70)
      motif_out <- motif_cached(words = top_words_ldavis, threshold_value = motif_threshold)
    }
  }
  
  if ("ccre" %in% analysis_steps) {
    advance_progress("Running cCRE overlap...")
    print("Running cCRE overlap...")
    ccreResult_table <- ccre_cached(words = rownames(top_words_table))
  }
  
  motifResult_table <- if (!is.null(motif_out)) motif_out$bm_all else NULL
  topMotifs <- if (!is.null(motif_out)) motif_out$topMotifs else character(0)
  
  topic_hybrid_words <- rownames(top_words_table)[grepl("_ON", rownames(top_words_table))]
  hybrid_expression <- (vocab[topic_hybrid_words, ])
  
  advance_progress("Finalizing results...")
  
  list(
    great = greatResult_table,
    go = goResult_table,
    ccre_overlap = ccreResult_table,
    top_words = top_words_table,
    motifs = motifResult_table,
    topMotifs = topMotifs,
    documents_topics = documents_topics,
    hybrid_expression = hybrid_expression,
    cell_names = unique(cell_ids_filtered[, 2]),
    cell_ids = cell_ids_filtered,
    topic_composition = topic_composition,
    umap_coords = umap_coords
  )
}

mmn <- memoise(final_result_tables, cache = cd)
