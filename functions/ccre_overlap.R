# ====================================================
# Script: cCRE Overlap Analysis
# Description: This script computes overlaps between 
# input genomic regions and cCRE reference datasets.
# Author: Cigdem Ak
# ====================================================
# Load genome reference
library(BSgenome.Hsapiens.UCSC.hg38)

library(GenomicRanges)
library(data.table)

# Function to find intersections between two BED-like data frames efficiently
intersectBeds <- function(bed1, bed2, pickLargestOverlap = FALSE) {
  
  # Convert BED data frames to GenomicRanges objects
  
  #gr1 <- GRanges(seqnames = bed1$chr, ranges = IRanges(start = bed1$start, end = bed1$end), seqinfo = seqinfo(BSgenome.Hsapiens.UCSC.hg38))
  #gr2 <- GRanges(seqnames = bed2$chr, ranges = IRanges(start = bed2$start, end = bed2$end), seqinfo = seqinfo(BSgenome.Hsapiens.UCSC.hg38))

  # Find overlaps using GenomicRanges
  overlaps <- findOverlaps(bed1, bed2)
  
  # Extract overlap indices
  overlapInd1 <- queryHits(overlaps)
  overlapInd2 <- subjectHits(overlaps)
  
  # Compute overlap length
  overlapLen <- width(pintersect(bed1[overlapInd1], bed2[overlapInd2]))
  
  if (pickLargestOverlap) {
    # Keep only the largest overlap for each region in bed1
    largest <- tapply(overlapLen, overlapInd1, which.max)
    return(list(overlapInd1[largest], overlapInd2[largest], overlapLen[largest]))
  } else {
    return(list(overlapInd1, overlapInd2, overlapLen))
  }
}

run_ccre_overlap <- function(words, ccre_path = "./data_ccre", ref_data_list = NULL) {
  if (is.null(ref_data_list)) {
    ref_files <- list.files(path = ccre_path, full.names = TRUE)
    
    # Read all cCRE files into a list
    ref_data_list <- lapply(ref_files, fread, header = FALSE, select = c(1,2,3,10))
    names(ref_data_list) <- gsub("_.*", "", basename(ref_files))
  }
  
  res <- list()
  
  for (ref_name in names(ref_data_list)) {
    print(ref_name)
    regions_obj <- ref_data_list[[ref_name]]
    colnames(regions_obj) <- c("chr", "start", "end", "ccre")
    
    # Process peaks efficiently
    peaks_obj <- as.data.frame(strcapture("^(.+?):(\\d+)-(\\d+)$", words, proto = list(chr = "", start = 0, end = 0)))
    peaks_obj <- peaks_obj[grepl("^chr", peaks_obj$chr), ]
    
    combo_peaks <- if (length(combo_words.df <- words[grepl(".*_ON$", words)])) 
      sapply(strsplit(combo_words.df, "_"), `[`, 3) else character(0)
    
    combo_obj <- if (length(combo_peaks)) {
      split_combo <- do.call(rbind, strsplit(combo_peaks, "[:-]"))
      data.frame(
        peak_name = combo_peaks,
        chr = split_combo[, 1],
        start = as.numeric(split_combo[, 2]),
        end = as.numeric(split_combo[, 3]),
        stringsAsFactors = FALSE
      ) |> subset(grepl("^chr", chr))
    } else data.frame()
    
    # Convert to GenomicRanges
    gr_regions <- GRanges(seqnames = regions_obj$chr, ranges = IRanges(start = regions_obj$start, end = regions_obj$end))
    gr_peaks <- GRanges(seqnames = peaks_obj$chr, ranges = IRanges(start = peaks_obj$start, end = peaks_obj$end))
    gr_combo <- GRanges(seqnames = combo_obj$chr, ranges = IRanges(start = combo_obj$start, end = combo_obj$end))
    
    # Compute overlaps
    peak_overlaps <- intersectBeds(gr_regions, gr_peaks)
    combo_overlaps <- intersectBeds(gr_regions, gr_combo)
 
    # Summarize results
    res[[ref_name]] <- c(table(regions_obj[peak_overlaps[[1]], 'ccre'])[c('dELS', 'pELS', 'PLS')],
                         table(regions_obj[combo_overlaps[[1]], 'ccre'])[c('dELS', 'pELS', 'PLS')])
  }
  
  # Convert list to matrix
  res_matrix <- do.call(cbind, res)
  rownames(res_matrix) <- paste0(c('dELS-', 'pELS-', 'PLS-'), rep(c('ATAC-peak', 'hybrid-peak'), each = 3))
  
  return(res_matrix)
}
