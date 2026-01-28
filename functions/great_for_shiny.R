library(data.table)
suppressMessages(library(rGREAT))
peaksToBed <- function(peaks) {
  if (length(peaks) == 0) return(NULL)  # Handle empty input efficiently
  
  # Efficiently clean and extract peak regions
  peaks_cleaned <- sub(".*_", "", peaks)  # Remove prefixes
  peaks_cleaned <- sub("_ON$", "", peaks_cleaned)  # Remove "_ON" suffix
  
  # Fast string splitting using data.table
  peaks_split <- tstrsplit(peaks_cleaned, "[:-]", type.convert = TRUE)
  peaks_bed <- data.table(chrom = peaks_split[[1]], 
                          start = peaks_split[[2]], 
                          end = peaks_split[[3]])
  
  # Identify hybrid peaks and mark them
  peaks_bed[, combo := fifelse(grepl("_ON", peaks), "YES", "NO")]
  
  # Remove non-standard chromosomes (scaffolds)
  valid_chroms <- paste0("chr", c(1:22, "X", "Y"))
  peaks_bed <- peaks_bed[chrom %in% valid_chroms]
  
  # Order by chromosome and start position
  setorder(peaks_bed, chrom, start)
  
  return(peaks_bed)
}

runGREAT <- function(bed, refSpecies = "hg38", ontology = "GO Biological Process") {
  supported_genomes <- c("hg38", "hg19", "mm9", "mm10")
  if (!refSpecies %in% supported_genomes) {
    warning("GREAT only supports: ", paste(supported_genomes, collapse = ", "), ". Skipping GREAT for: ", refSpecies)
    return(NULL)
  }
  great_job <- submitGreatJob(bed, genome = refSpecies, request_interval = 0)
  
  if (inherits(great_job, c("warning", "ERROR"))) {
    warning("\nSkipping topic due to GREAT warning/error.\n")
    return(NULL)
  }
  
  result <- getEnrichmentTable(great_job, ontology = "GO Biological Process")
  return(result)
}

# Precompile regular expressions for efficiency
peak_pattern <- ".*[0-9]+[-][0-9]+$"
hybrid_pattern <- ".*_ON"

great_function <- function(words, data) {  
  print('I am in great_for_shiny')
  #traceback()
  
  combo_words.df <- words[grepl(hybrid_pattern, words)]
  
  if (length(combo_words.df) > 0) {
    combo_peaks <- unlist(strsplit(combo_words.df, "_"))[seq(3, length(combo_words.df) * 4, by = 4)]
  } else {
    combo_peaks <- character(0)  # More memory-efficient than NULL
  }
  
  peaks <- words[grepl(peak_pattern, words)]
  peaks.df <- unique(c(combo_peaks, peaks))
  
  # Convert peaks to BED format only if not empty
  if (length(peaks.df) == 0) {
    return(NULL)
  }
  peaks.df <- peaksToBed(peaks.df)
  
  # Run GREAT analysis with optimized species selection
  refSpecies <- ifelse(data == "mm10", "mm10", "hg38")
  return(runGREAT(bed = peaks.df, refSpecies = refSpecies))
}
