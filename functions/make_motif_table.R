
make_motif_table <- function(words, threshold_value = NULL) {
  
  # Process peaks efficiently
  peaks_obj <- as.data.frame(strcapture("^(.+?):(\\d+)-(\\d+)$", words, proto = list(chr = "", start = 0, end = 0)))
  peaks_obj <- peaks_obj[grepl("^chr", peaks_obj$chr), ]
  colnames(peaks_obj) <- c("chr", "start", "end")

  topic_peaks <- GenomicRanges::resize(
    GRanges(seqnames = peaks_obj$chr, ranges = IRanges(peaks_obj$start, peaks_obj$end)),
    width = 500,
    fix = "center"
  )
  test_seq <- getSeq(BSgenome.Hsapiens.UCSC.hg38, topic_peaks)
  names(test_seq) <- as.character(topic_peaks)
  
  if (is.null(threshold_value)) {
    threshold_value <- getOption("epiconfig.motif_threshold", 70)
  }
  score_thresh <- paste0(threshold_value, "%")

  bm_all <- getPwmMatches(
    ex_pfm, test_seq, min_score = score_thresh, best_only = TRUE, break_ties = "all",
    mc.cores = cores
  )
 # countPwmMatches(ex_pfm, test_seq, min_score = score_thresh, mc.cores = cores)
  
  # precompute expensive positions once
  res_pos   <- testMotifPos(bm_all, mc.cores = cores)
  topMotifs <- rownames(subset(res_pos, p < 0.05))
  
  # return both (or more) things
  list(bm_all = bm_all, res_pos = res_pos, topMotifs = topMotifs)
}
