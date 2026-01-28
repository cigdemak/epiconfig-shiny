library(topGO)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(GO.db)
library(stringr)
library(data.table)

runGO <- function(genes, background, topic, nChar = 100, format = "symbol") {
  # Convert background to binary factor
  background_genes <- factor(as.integer(background %in% genes), levels = c(0,1))
  names(background_genes) <- background
  
  # Check if all background genes are present in input
  if (all(background_genes == 1)) {
    cat("\nWARNING:\nAll model background genes found in vocabulary for ", topic, ".\nSkipping topGO.\n")
    return(NULL)
  }
  
  # Initialize topGO
  GOdata <- new("topGOdata",
                description = topic,
                allGenes = background_genes,
                ontology = "BP",
                annot = annFUN.org,
                mapping = "org.Hs.eg.db",
                ID = format)
  
  # Run Fisher test
  resultFisher <- runTest(GOdata, algorithm = "classic", statistic = "fisher")
  
  # Extract top results
  resultTable <- GenTable(GOdata,
                          classicFisher = resultFisher,
                          orderBy = "classicFisher",
                          ranksOf = "classicFisher",
                          numChar = nChar,
                          topNodes = min(500, length(resultFisher@score)))  # Limit top nodes to prevent performance issues
  
  resultTable$classicFisher <- as.numeric(resultTable$classicFisher)
  
  return(resultTable)
}

go_function <- function(words, method, topic, background) {
  print("I am in go_for_shiny")
  
  print('Extracting genes from words')
  
  if (method == 'concatenate') {
    genes.df <- words[!grepl(".*[0-9]+[-][0-9]+", words)]
  } else if (method == 'hybrid') {
    # Extract genes efficiently
    combo_words.df <- words[grepl(".*_ON$", words)]  # Match words ending in "_ON"
    combo_genes <- unique(str_extract(combo_words.df, "^[^_]+"))  # Extract first part before "_"
    
    genes <- words[!grepl(".*[0-9]+[-][0-9]+$", words)]  # Exclude region-based words
    genes.df <- unique(c(combo_genes, genes))
  }
  
  # Minimum gene check
  if (length(genes.df) < 10) {
    cat("WARNING:\nOnly ", length(genes.df), " genes in topic vocabulary. GO results may be inaccurate.\n")
  }
  
  print('Running the GO function')
  return(runGO(genes.df, background, as.character(topic)))
}
