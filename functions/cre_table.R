library(dplyr)
library(GenomicRanges)
cre_table <- function(words, method, data, all_regions){
  print('I am in cre_table')
  if(method == 'concatenate'){
    peaks <- words[grepl(".*[0-9]+[-][0-9]+", words)]
    combo_peaks <- NULL
  } else if(method == 'hybrid'){
    combo_words.df <-  words[grepl(".*_ON", words)]#words[grepl(".*:[0-9]+[-][0-9]+_ON", words)]
    if(length(combo_words.df)>0){
      combo_peaks <- unlist(strsplit(combo_words.df, "_"))[seq(3, length(combo_words.df)*4, by = 4)]
    } else {combo_peaks <- NULL}
    peaks <- words[grepl(".*[0-9]+[-][0-9]+$", words)]
  }
  
  if (data == "mm10") {
    regions_obj <- (chromVAR::getPeaks(filename = './data/mm10-cCREs.bed', sort_peaks = TRUE, extra_cols = c()))
    meta <- read.table(file =  './data/mm10-cCREs.bed', header = FALSE, sep = "\t")
  } else {
    regions_obj <- (chromVAR::getPeaks(filename = './data/GRCh38-cCREs.bed', sort_peaks = TRUE, extra_cols = c()))
    meta <- read.table(file =  './data/GRCh38-cCREs.bed', header = FALSE, sep = "\t")
  }
  
  if(method =='hybrid'){
    if(length(peaks)!=0){
      peaks_obj <- data.frame(peak_name = peaks) %>%
        tidyr::separate(peak_name, c("chr","start","end"), sep = "[:-]", remove = FALSE) %>%
        .[startsWith(.$chr, "chr"), ] %>%
        as("GRanges")
    }
    print(combo_peaks)
    if(!is.null(combo_peaks)){
      combo_peaks_obj <-  data.frame(peak_name = combo_peaks) %>%
        tidyr::separate(peak_name, c("chr","start","end"), sep = "[:-]", remove = FALSE) %>%
        .[startsWith(.$chr, "chr"), ] %>%
        as("GRanges")
    }
    if(length(peaks)!=0){
      peak_overlaps <- as.data.frame(findOverlaps(query = regions_obj, 
                                                  subject = peaks_obj))
      colnames(peak_overlaps) <- c("cCRE", "peak")
    }
    if(!is.null(combo_peaks)){
      combo_peak_overlaps <- as.data.frame(findOverlaps(query = regions_obj, 
                                                        subject = combo_peaks_obj))
      colnames(combo_peak_overlaps) <- c("cCRE", "peak")
    }
    all_peaks_obj <-  data.frame(peak_name = all_regions) %>%
      tidyr::separate(peak_name, c("chr","start","end"), sep = "[:-]", remove = FALSE) %>%
      .[startsWith(.$chr, "chr"), ] %>%
      as("GRanges")
    
    all_peak_overlaps <- as.data.frame(findOverlaps(query = regions_obj, 
                                                    subject = all_peaks_obj))
    colnames(all_peak_overlaps) <- c("cCRE", "peak")
    
    all_cre.df <- table(meta$V6) 
    print(all_cre.df)
    all_peak_overlaps.df <- table(meta$V6[all_peak_overlaps$cCRE])
    if(length(peaks)!=0){
      peak_overlaps.df <- table(meta$V6[peak_overlaps$cCRE])
    }else{
      peak_overlaps.df <- NULL
    }
    if(!is.null(combo_peaks)){
      combo_peak_overlaps.df <- table(meta$V6[combo_peak_overlaps$cCRE])
      print(meta$V6[combo_peak_overlaps$cCRE])
      print(combo_peak_overlaps.df)
    }
    
    if(!is.null(combo_peaks)){
      non_overlapping_combo <- length(setdiff(1:length(combo_peaks_obj),unique(combo_peak_overlaps$peak)))
    }
    if(length(peaks)!=0){
      non_overlapping_peak <- length(setdiff(1:length(peaks_obj),unique(peak_overlaps$peak)))
    }else{
      non_overlapping_peak <- NULL
    }
    if(!is.null(combo_peaks)){
      cre_table <- (cbind(c(
        all_cre.df/sum(all_cre.df),
        all_peak_overlaps.df/sum(all_peak_overlaps.df),
        peak_overlaps.df/sum(peak_overlaps.df), 
        combo_peak_overlaps.df/sum(combo_peak_overlaps.df)),
        c(
          rep('all_cre', length(unique(meta$V6))),
          rep('all_peaks', length(unique(meta$V6[all_peak_overlaps$cCRE]))), 
          rep('atac_peaks',  ifelse(length(peaks)==0, 0, length(unique(meta$V6[peak_overlaps$cCRE])))), 
          rep('hybrid_peaks', length(unique(meta$V6[combo_peak_overlaps$cCRE]))))))
      cre_table <- cbind(rownames(cre_table), cre_table)
      colnames(cre_table) <- c('CREs', 'overlaps', 'groups')
      cre_table <- rbind(cre_table,
                         c('No-ovelap', ifelse(length(peaks)==0,0,non_overlapping_peak/sum(peak_overlaps.df)), 'atac_peaks'),
                         c('No-ovelap', non_overlapping_combo/sum(combo_peak_overlaps.df), 'hybrid_peaks'))
    }else{
      cre_table <- (cbind(c(
        all_cre.df/sum(all_cre.df),
        all_peak_overlaps.df/sum(all_peak_overlaps.df),
        peak_overlaps.df/sum(peak_overlaps.df)
      ),
      c(
        rep('all_cre', length(unique(meta$V6))),
        rep('all_peaks', length(unique(meta$V6[all_peak_overlaps$cCRE]))), 
        rep('atac_peaks', length(unique(meta$V6[peak_overlaps$cCRE])))
      )))
      cre_table <- cbind(rownames(cre_table), cre_table)
      colnames(cre_table) <- c('CREs', 'overlaps', 'groups')
      cre_table <- rbind(cre_table,
                         c('No-ovelap', non_overlapping_peak/sum(peak_overlaps.df), 'atac_peaks'))
    }
  }else{
    peaks_obj <- data.frame(peak_name = peaks) %>%
      tidyr::separate(peak_name, c("chr","start","end"), sep = "[:-]", remove = FALSE) %>%
      .[startsWith(.$chr, "chr"), ] %>%
      as("GRanges")
    
    peak_overlaps <- as.data.frame(findOverlaps(query = regions_obj, 
                                                subject = peaks_obj))
    colnames(peak_overlaps) <- c("cCRE", "peak")
    
    all_peaks_obj <-  data.frame(peak_name = all_regions) %>%
      tidyr::separate(peak_name, c("chr","start","end"), sep = "[:-]", remove = FALSE) %>%
      .[startsWith(.$chr, "chr"), ] %>%
      as("GRanges")
    
    all_peak_overlaps <- as.data.frame(findOverlaps(query = regions_obj, 
                                                    subject = all_peaks_obj))
    colnames(all_peak_overlaps) <- c("cCRE", "peak")
    
    all_cre.df <- table(meta$V6) 
    
    all_peak_overlaps.df <- table(meta$V6[all_peak_overlaps$cCRE])
    peak_overlaps.df <- table(meta$V6[peak_overlaps$cCRE])
    
    non_overlapping_peak <- length(setdiff(1:length(peaks_obj),unique(peak_overlaps$peak)))
    
    cre_table <- (cbind(c(
      all_cre.df/sum(all_cre.df),
      all_peak_overlaps.df/sum(all_peak_overlaps.df),
      peak_overlaps.df/sum(peak_overlaps.df)),
      c(
        rep('all_cre', length(unique(meta$V6))),
        rep('all_peaks', length(unique(meta$V6[all_peak_overlaps$cCRE]))), 
        rep('atac_peaks', length(unique(meta$V6[peak_overlaps$cCRE]))))))
    cre_table <- cbind(rownames(cre_table), cre_table)
    colnames(cre_table) <- c('CREs', 'overlaps', 'groups')
    cre_table <- rbind(cre_table,
                       c('No-ovelap', non_overlapping_peak/sum(peak_overlaps.df), 'atac_peaks'))
    
  }
  print(cre_table)
  return(cre_table)
}
