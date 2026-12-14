#!/usr/bin/env Rscript
 
#### PROCESSING ASV with Dada2 PIPELINE ####
# Date :   11/2026
# Lieu :   Lyon, France
# Projet : Piège à sédiments métabaroding
# Caractèrisation de diverisité multitaxonomique (Diatomées, Insectes, Poissons) dans les sédiments capturé par des pièges à sédiments dans le Rhône.

# Auteur : Arthur DROUET
# Equipe : Johan PANSU (LEHNA, CNRS), Arthur DROUET (RIVERLY, INRAE), David EME (RIVERLY, INRAE), Maxime LOGEZ (RIVERLY, INRAE), Mathieu TOCABEN (LEHNA, CNRS)
# Titre :  Preprocess Script

# Steps of Processing :
# 1. Paths and working directory
# 2. Sample names
# 3. Filter & trim
# 4. Learning errors + plots
# 5. Denoising (dada)
# 6. Merge pairs + sequence table
# 7. Remove chimeras
# 8. Track reads
# 9. Export
# 10. Save Image

# Objectif :
# Utiliser Dada2 pour nettoyer les séquences et obetenur des ASVs.

#### 0. Configuration ####
ROOT <- "c:/Users/adrouet/Documents/RhonEco/MB_PAP_LTS_MultiTaxa"
setwd(ROOT)
Data <- "Raw_Data" # ou Raw_MiniData
WORKDIR <- file.path("Results", "2.Traitement_de_données", Data)
RAWDATA <- file.path("Data", Data)
INPUTDIR <- file.path(WORKDIR, "1_Preprocessing", "A_E1Tags_E2Primers", "RemovePrimer")

# Nouveau dossier pour ne pas écraser les résultats des simulations précédentes.
OUTPUTDIR <- file.path(WORKDIR, "2_ProcessingASV", "A_E1Tags_E2Primers")

for (Folder in c("Obj", "Figure", "Output", "Log", "Subset")) {
  dir.create(file.path(OUTPUTDIR, Folder), recursive = TRUE, showWarnings = FALSE)
}

LOGFILE <- file.path(OUTPUTDIR, "Log", "Processing_Dada2.log")

# Optional: save/load the full R session (useful as a checkpoint)
# save.image(file = file.path(SCRIPTDIR, "Script_Dada2.RData"))
# RDATA <- file.path(SCRIPTDIR, "Script_Dada2.RData")

# Load Package Dada2
library(dada2)
cat("dada2 version:", as.character(packageVersion("dada2")), "\n")
library(ggplot2)
cat("ggplot2 version:", as.character(packageVersion("ggplot2")), "\n")
library(ShortRead)
cat("ShortRead version:", as.character(packageVersion("ShortRead")), "\n")
library(dplyr)
cat("dplyr version:", as.character(packageVersion("dplyr")), "\n")
library(patchwork)
cat("patchwork version:", as.character(packageVersion("patchwork")), "\n")

# Fonction

log_msg <- function(...) {
  txt <- paste(..., collapse=" ")
  cat(txt, "\n")
  cat(txt, "\n", file=LOGFILE, append=TRUE)
}

Export <- function(x, name) {
  write.csv(x, file.path(OUTPUTDIR,"Output",paste0(name,".csv")), row.names=FALSE)
}

SavePlot <- function(p, name, w=12, h=8) {
  ggsave(file.path(OUTPUTDIR,"Figure",paste0(name,".pdf")), p, width=w, height=h, units="in")
}

plot_EE <- function(fq_paths, out_pdf, title) {
  EE_all <- numeric()
  cat("Computing EE:", title, "\n")
  for (p in fq_paths) {
    fq <- readFastq(p)
    q  <- as(quality(fq), "matrix")
    EE <- rowSums(10^(-q/10))
    EE_all <- c(EE_all, EE)
    rm(fq, q, EE)
    gc()
  }

  pdf(out_pdf, width = 8, height = 6)
  h <- hist(EE_all, breaks = 200, plot = FALSE)
  plot(h,
       main = paste0(title, "\nN = ", length(EE_all)),
       xlab = "Expected Errors",
       ylab = "Reads",
       xlim = c(0, 10),
       col = "grey80",
       border = "grey30")
  abline(v = 1:5, lty = 2, col = "red")
  dev.off()
  cat("Saved:", out_pdf, "\n")
}
############################################################################################
############################################################################################

### 2. Sample names & Errors diagnostic ####
cat("2. Sample names & Errors diagnostic\n")
fnFs <- sort(list.files(INPUTDIR, pattern="_R1_RemovePrimer\\.fastq(\\.gz)?$", full.names=TRUE))
fnRs <- sort(list.files(INPUTDIR, pattern="_R2_RemovePrimer\\.fastq(\\.gz)?$", full.names=TRUE))

cat("Forward:", length(fnFs), " | Reverse:", length(fnRs), "\n")

sample.names <- sub("_R1_RemovePrimer\\.fastq(\\.gz)?$", "", basename(fnFs))
cat("Samples detected:", length(sample.names), "\n")

### 3. Filter & trim ####
cat("3. Filter & trim\n")

# Output files
filtFs <- file.path(OUTPUTDIR, "Filt", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(OUTPUTDIR, "Filt", paste0(sample.names, "_R_filt.fastq.gz"))

names(filtFs) <- sample.names
names(filtRs) <- sample.names

# Initialize output list
out_list <- list()

# Loop over samples
for (Sample in sample.names) {
  
  # Filtering parameters according to the marker
  if (grepl("^RH", Sample) & grepl("_FISH_", Sample)) {
    
    MaxEE <- c(1, 1)
    
  } else {
    
    MaxEE <- c(2, 2)
    
  }
  
  # Display current sample and parameters
  cat(Sample, "| maxEE:", MaxEE, "\n")
  
  # Filter and trim
  out_list[[Sample]] <- filterAndTrim(
    fnFs[match(Sample, sample.names)],
    filtFs[Sample],
    fnRs[match(Sample, sample.names)],
    filtRs[Sample],
    truncLen = c(0, 0),
    maxN = 0,
    maxEE = MaxEE,
    minLen = 20,
    truncQ = 2,
    rm.phix = TRUE,
    compress = TRUE,
    multithread = FALSE
  )
}

# Combine filtering results
out <- do.call(rbind, out_list)
rownames(out) <- sample.names

print(head(out))
saveRDS(out, file.path(OUTPUTDIR, "Obj", "filterAndTrim_out.rds"))
write.csv(out, file.path(OUTPUTDIR, "Output", "post.filt.csv"), quote = FALSE)

#out <- readRDS(file.path(OUTPUTDIR, "Obj", "filterAndTrim_out.rds"))

# Keep only samples with reads after filtering (2nd column) AND existing files
keep_idx <- out[, 2] > 0
filtFs <- filtFs[keep_idx]
filtRs <- filtRs[keep_idx]
sample.names <- sample.names[keep_idx]

keep_files <- file.exists(filtFs) & file.exists(filtRs)
filtFs <- filtFs[keep_files]
filtRs <- filtRs[keep_files]
sample.names <- sample.names[keep_files]

cat("Samples kept:", length(sample.names), "\n")


### 4. Learn errors ####
cat("4. Learn errors\n")

# 1e8
errF <- learnErrors(filtFs, nbases = 1e8, randomize = TRUE, multithread = TRUE)
errR <- learnErrors(filtRs, nbases = 1e8, randomize = TRUE, multithread = TRUE)

saveRDS(errF, file.path(OUTPUTDIR, "Obj", "errF.rds"))
saveRDS(errR, file.path(OUTPUTDIR, "Obj", "errR.rds"))

#errF <- readRDS(file.path(OUTPUTDIR, "Obj", "errF.rds"))
#errR <- readRDS(file.path(OUTPUTDIR, "Obj", "errR.rds"))

pdf(file.path(OUTPUTDIR, "Figure", "DADA2_ErrorModels_1e8.pdf"), width = 8, height = 6)
plotErrors(errF, nominalQ = TRUE)
plotErrors(errR, nominalQ = TRUE)
dev.off()

# # 5e8
# errF_5e8 <- learnErrors(filtFs, nbases = 5e8, randomize = TRUE, multithread = TRUE)
# errR_5e8 <- learnErrors(filtRs, nbases = 5e8, randomize = TRUE, multithread = TRUE)
# 
# saveRDS(errF_5e8, file.path(OUTPUTDIR, "Obj", "errF_5e8.rds"))
# saveRDS(errR_5e8, file.path(OUTPUTDIR, "Obj", "errR_5e8.rds"))
# 
errF_5e8 <- readRDS(file.path(OUTPUTDIR, "Obj", "errF_5e8.rds"))
errR_5e8 <- readRDS(file.path(OUTPUTDIR, "Obj", "errR_5e8.rds"))
# 
# pdf(file.path(OUTPUTDIR, "Figure", "DADA2_ErrorModels_5e8.pdf"), width = 8, height = 6)
# plotErrors(errF_5e8, nominalQ = TRUE)
# plotErrors(errR_5e8, nominalQ = TRUE)
# dev.off()

## 5. Denoise ####
cat("5. Denoise\n")

dadaFs <- dada(filtFs, err = errF, multithread = FALSE)
dadaRs <- dada(filtRs, err = errR, multithread = FALSE)

print(dadaFs[[1]])

### 6. Merge + seqtab + fasta ####
cat("6. Merge + seqtab + fasta\n")

mergers <- mergePairs(
  dadaFs, filtFs, 
  dadaRs, filtRs, 
  minOverlap  = 12,   # 12 : default
  maxMismatch = 0, # 0 : default
  verbose = TRUE)

print(head(mergers[[1]]))

seqtab <- makeSequenceTable(mergers)
saveRDS(mergers, file.path(OUTPUTDIR, "Obj", "mergers.rds"))


# 
# # Number of reads after denoising
# getN <- function(x) sum(getUniques(x))
# 
# # Merge statistics
# MergeStats <- data.frame(
#   Sample = sample.names,
#   Denoised_F = sapply(dadaFs, getN),
#   Denoised_R = sapply(dadaRs, getN),
#   Merged = sapply(mergers, function(x) sum(x$abundance))
# )
# 
# # Identify markers
# MergeStats$Marker <- "DIA"
# 
# MergeStats$Marker[grepl("_INSE_", MergeStats$Sample)] <- "INSE"
# MergeStats$Marker[grepl("_FISH_", MergeStats$Sample)] <- "FISH"
# 
# # Merge retention (%)
# MergeStats$Retention <- 100 * MergeStats$Merged /
#   pmin(MergeStats$Denoised_F, MergeStats$Denoised_R)
# 
# head(MergeStats)
# write.csv(MergeStats, file.path(OUTPUTDIR, "Output", "MergeStats.csv"), quote = FALSE)
# 
# MergeStatsPlot <- ggplot(MergeStats, aes(x = Marker, y = Retention, fill = Marker)) +
#   geom_boxplot() +
#   geom_jitter(width = 0.15, alpha = 0.3) +
#   scale_fill_manual(values = c(
#     DIA = "#D73027",
#     INSE = "#1A9850",
#     FISH = "#4575B4"
#   )) +
#   labs(
#     title = "Merge retention by marker",
#     x = "Marker",
#     y = "Retention (%)"
#   ) +
#   theme_bw()
# 
# ggsave(
#   file.path(OUTPUTDIR, "Figure", "MergeStats.pdf"),
#   plot = MergeStatsPlot,
#   width = 8,
#   height = 6,
#   units = "in"
# )
# 
# MergeDiag <- data.frame()
# 
# for (i in seq_along(mergers)) {
#   
#   df <- mergers[[i]]
#   
#   if (nrow(df) == 0) next
#   
#   df$Sample <- sample.names[i]
#   df$Marker <- MergeStats$Marker[i]
#   df$Length <- nchar(df$sequence)
#   
#   MergeDiag <- rbind(MergeDiag, df)
#   
# }
# 
# MergeDiagPlot <- ggplot(MergeDiag, aes(x = Length, weight = abundance, fill = Marker)) +
#   geom_histogram(binwidth = 1) +
#   facet_wrap(~ Marker, scales = "free") +
#   labs(
#     title = "Merged sequence length distribution",
#     x = "Sequence length (bp)",
#     y = "Number of reads"
#   ) +
#   theme_bw()
# 
# ggsave(
#   file.path(OUTPUTDIR, "Figure", "MergeDiag.pdf"),
#   plot = MergeDiagPlot,
#   width = 8,
#   height = 6,
#   units = "in"
# )
# 
# MergeDiagPlot2 <- ggplot(MergeDiag, aes(x = nmatch, weight = abundance, fill = Marker)) +
#   geom_histogram(binwidth = 1) +
#   facet_wrap(~ Marker, scales = "free") +
#   labs(
#     title = "Overlap length distribution",
#     x = "Number of matching bases",
#     y = "Number of reads"
#   ) +
#   theme_bw()
# 
# ggsave(
#   file.path(OUTPUTDIR, "Figure", "MergeDiag2.pdf"),
#   plot = MergeDiagPlot2,
#   width = 8,
#   height = 6,
#   units = "in"
# )
# 
# # Bon pour DIA et FISH mais pour INSE il y a une plus faible rétention à cette étape. Pourquoi ?
# idx <- which(MergeStats$Marker == "INSE")
# 
# mergers_INSE_diag <- mergePairs(
#   dadaFs[idx], filtFs[idx],
#   dadaRs[idx], filtRs[idx],
#   minOverlap = 12,
#   maxMismatch = 0,
#   returnRejects = TRUE,
#   verbose = TRUE
# )
# 
# MergeINSE <- do.call(rbind, mergers_INSE_diag)
# 
# Rejected <- subset(MergeINSE, accept == FALSE)
# 
# aggregate(
#   abundance ~ nmismatch + nindel,
#   data = Rejected,
#   FUN = sum
# )
# 
# DiagInsePlot <- ggplot(Rejected, aes(x = nmatch, weight = abundance)) +
#   geom_histogram(binwidth = 1) +
#   geom_vline(
#     xintercept = 12,
#     color = "red",
#     linetype = "dashed"
#   ) +
#   labs(
#     title = "Overlap distribution of rejected INSE pairs",
#     x = "Number of matching bases",
#     y = "Number of rejected reads"
#   ) +
#   theme_bw()
# 
# ggsave(
#   file.path(OUTPUTDIR, "Figure", "DiagInse.pdf"),
#   plot = DiagInsePlot,
#   width = 8,
#   height = 6,
#   units = "in"
# )
# 
# mergers_INSE_diag1 <- mergePairs(
#   dadaFs[idx], filtFs[idx],
#   dadaRs[idx], filtRs[idx],
#   minOverlap = 12,
#   maxMismatch = 1,
#   returnRejects = TRUE,
#   verbose = TRUE
# )
# 
# MergeINSE1 <- do.call(rbind, mergers_INSE_diag1)
# 
# # maxMismatch = 0
# aggregate(abundance ~ accept, MergeINSE, sum)
# # maxMismatch = 1
# aggregate(abundance ~ accept, MergeINSE1, sum)
# 
# MergeINSE$MaxMismatch <- "0"
# MergeINSE1$MaxMismatch <- "1"
# 
# Comparison <- rbind(MergeINSE, MergeINSE1)
# 
# ComparaisonPlotMishmatch1vs2 <- ggplot(Comparison, aes(
#   x = nmatch,
#   weight = abundance,
#   fill = accept
# )) +
#   geom_histogram(binwidth = 1) +
#   facet_wrap(~ MaxMismatch, ncol = 1) +
#   labs(
#     title = "INSE - Comparison of merging parameters",
#     x = "Number of matching bases",
#     y = "Number of reads",
#     fill = "Accepted"
#   ) +
#   theme_bw()
# 
# ggsave(
#   file.path(OUTPUTDIR, "Figure", "ComparaisonPlotMishmatch1vs2.pdf"),
#   plot = ComparaisonPlotMishmatch1vs2,
#   width = 8,
#   height = 6,
#   units = "in"
# )
# 
# MergeLength <- data.frame()
# for (i in seq_along(idx)) {
#   df <- mergers_INSE_diag[[i]]
#   if (nrow(df) == 0) next
#   SeqF <- names(getUniques(dadaFs[[idx[i]]]))
#   SeqR <- names(getUniques(dadaRs[[idx[i]]]))
#   df$Seq_F <- SeqF[df$forward]
#   df$Seq_R <- SeqR[df$reverse]
#   df$Length_F <- nchar(df$Seq_F)
#   df$Length_R <- nchar(df$Seq_R)
#   df$Sample <- sample.names[idx[i]]
#   MergeLength <- rbind(MergeLength, df)
# }
# 
# MergeLengthSummary <- aggregate(
#   abundance ~ Length_F + Length_R + accept,
#   data = MergeLength,
#   FUN = sum
# )
# 
# MergeLengthPlot <- ggplot(
#   MergeLengthSummary,
#   aes(x = Length_F, y = Length_R, fill = abundance)
# ) +
#   geom_tile(width = 1, height = 1) +
#   facet_wrap(~ accept) +
#   scale_fill_viridis_c(trans = "log10") +
#   labs(
#     title = "INSE - Read lengths and merge acceptance",
#     x = "Forward length (bp)",
#     y = "Reverse length (bp)",
#     fill = "Reads"
#   ) +
#   theme_bw()
# 
# ggsave(
#   file.path(OUTPUTDIR, "Figure", "MergeLengthPlot.pdf"),
#   plot = MergeLengthPlot,
#   width = 8,
#   height = 6,
#   units = "in"
# )
# 
# Rejected <- subset(MergeLength, accept == FALSE)
# RejectedPairs <- aggregate(
#   abundance ~ Seq_F + Seq_R,
#   data = Rejected,
#   FUN = sum
# )
# RejectedPairs <- RejectedPairs[
#   order(RejectedPairs$abundance, decreasing = TRUE),
# ]
# RejectedPairs$Frequency <- 100 *
#   RejectedPairs$abundance / sum(RejectedPairs$abundance)
# RejectedPairs$Cumulative <- cumsum(RejectedPairs$Frequency)
# head(RejectedPairs, 10)
# 
# RejectedPairs$Rank <- seq_len(nrow(RejectedPairs))
# RejectedPairsPlot <- ggplot(
#   RejectedPairs,
#   aes(x = Rank, y = Cumulative)
# ) +
#   geom_line() +
#   scale_x_log10() +
#   geom_hline(
#     yintercept = 50,
#     linetype = "dashed",
#     color = "red"
#   ) +
#   labs(
#     title = "INSE - Cumulative abundance of rejected pairs",
#     x = "Sequence pair rank (log10)",
#     y = "Cumulative abundance (%)"
#   ) +
#   theme_bw()
# 
# ggsave(
#   file.path(OUTPUTDIR, "Figure", "RejectedPairsPlot.pdf"),
#   plot = RejectedPairsPlot,
#   width = 8,
#   height = 6
# )
# 
# # Nombre de combinaisons distinctes rejetées
# nrow(RejectedPairs)
# 
# # Proportion des rejets expliquée par le top 10
# sum(head(RejectedPairs$Frequency, 10))
# 
# # Nombre de combinaisons expliquant 50 % des rejets
# which(RejectedPairs$Cumulative >= 50)[1]
# 
# RejectedPairs$N_PCR <- 0
# 
# for (i in seq_len(nrow(RejectedPairs))) {
#   
#   Match <- Rejected$Seq_F == RejectedPairs$Seq_F[i] &
#     Rejected$Seq_R == RejectedPairs$Seq_R[i]
#   
#   RejectedPairs$N_PCR[i] <- length(
#     unique(Rejected$Sample[Match])
#   )
# }
# 
# head(RejectedPairs[, c(
#   "abundance",
#   "Frequency",
#   "Cumulative",
#   "N_PCR"
# )], 10)
# 
# library(Biostrings)
# 
# Top10 <- head(RejectedPairs, 10)
# 
# # Forward
# SeqF <- DNAStringSet(Top10$Seq_F)
# names(SeqF) <- paste0("INSE_Rejected_", 1:10, "_F")
# 
# # Reverse
# SeqR <- DNAStringSet(Top10$Seq_R)
# names(SeqR) <- paste0("INSE_Rejected_", 1:10, "_R")
# 
# # Export FASTA
# writeXStringSet(
#   c(SeqF, SeqR),
#   file.path(OUTPUTDIR, "Output", "INSE_Rejected_Top10.fasta")
# )
# 
# ## Tout ce qui est retirer des Inse correspond à des bacterie dans blastNCBI

### Export ASV ####
### 7. Build sequence tables ####
cat("7. Build sequence tables\n")

# Identify groups
Group <- rep(NA_character_, length(sample.names))

Group[grepl("^DB|^PosCtl", sample.names)] <- "DB_DIA"
Group[grepl("^RH", sample.names) & grepl("_DIA_", sample.names)] <- "RH_DIA"
Group[grepl("^RH", sample.names) & grepl("_INSE_", sample.names)] <- "RH_INSE"
Group[grepl("^RH", sample.names) & grepl("_FISH_", sample.names)] <- "RH_FISH"

# Check groups
table(Group, useNA = "always")

stopifnot(!anyNA(Group))
stopifnot(length(mergers) == length(sample.names))
stopifnot(identical(names(mergers), sample.names))

# Build sequence tables
SeqTables <- list()

for (G in unique(Group)) {
  
  cat("Build sequence table:", G, "\n")
  
  # Select PCR replicates
  idx <- which(Group == G)
  
  # Build sequence table
  seqtab <- makeSequenceTable(mergers[idx])
  
  # Store sequence table
  SeqTables[[G]] <- seqtab
  
  # Save RDS
  saveRDS(
    seqtab,
    file.path(OUTPUTDIR, "Obj", paste0("seqtab_", G, ".rds"))
  )
  
  # Export CSV
  write.csv(
    seqtab,
    file.path(OUTPUTDIR, "Output", paste0("SeqTable_", G, ".csv")),
    quote = FALSE
  )
}

# Number of PCR replicates and ASVs
lapply(SeqTables, dim)

# Number of reads
sapply(SeqTables, sum)

# Build sequence tables with ASV identifiers, mapping and FASTA
for (G in names(SeqTables)) {
  
  # Retrieve sequence table
  seqtab_ID <- SeqTables[[G]]
  
  # Retrieve ASV sequences
  asv_seqs <- as.character(colnames(seqtab_ID))
  
  # Create ASV identifiers
  asv_ids <- if (length(asv_seqs) > 0) {
    paste0(G, "_ASV", seq_along(asv_seqs))
  } else {
    character(0)
  }
  
  # Replace sequences with ASV identifiers
  colnames(seqtab_ID) <- asv_ids
  
  # Export sequence table with ASV identifiers
  write.table(
    seqtab_ID,
    file.path(OUTPUTDIR, "Output", paste0("SeqTable_ASVID_", G, ".tsv")),
    sep = "\t",
    quote = FALSE,
    row.names = TRUE,
    col.names = NA
  )
  
  # Build ASV mapping
  asv_map <- data.frame(
    ASV_ID = asv_ids,
    Sequence = asv_seqs,
    stringsAsFactors = FALSE
  )
  
  # Export ASV mapping
  write.table(
    asv_map,
    file.path(OUTPUTDIR, "Output", paste0("ASV_map_", G, ".tsv")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  # Build FASTA
  fasta_lines <- if (length(asv_ids) > 0) {
    c(rbind(paste0(">", asv_ids), asv_seqs))
  } else {
    character(0)
  }
  
  # Export FASTA
  writeLines(
    fasta_lines,
    file.path(OUTPUTDIR, "Output", paste0("ASV_", G, ".fasta"))
  )
}

### 8. Remove chimeras ####
cat("8. Remove chimeras\n")

# Identify groups
Groups <- c("DB_DIA", "RH_DIA", "RH_INSE", "RH_FISH")

# Initialize list
SeqTables_NoChim <- list()

for (G in Groups) {
  
  cat("Remove chimeras:", G, "\n")
  
  # Load sequence table
  seqtab <- readRDS(
    file.path(OUTPUTDIR, "Obj", paste0("seqtab_", G, ".rds"))
  )
  
  # Load original ASV mapping
  asv_map <- read.delim(
    file.path(OUTPUTDIR, "Output", paste0("ASV_map_", G, ".tsv")),
    stringsAsFactors = FALSE
  )
  
  # Remove chimeras
  if (ncol(seqtab) > 0) {
    
    seqtab.nochim <- removeBimeraDenovo(
      seqtab,
      method = "consensus",
      multithread = TRUE,
      verbose = TRUE
    )
    
  } else {
    
    seqtab.nochim <- seqtab
  }
  
  # Store sequence table without chimeras
  SeqTables_NoChim[[G]] <- seqtab.nochim
  
  # Save RDS
  saveRDS(
    seqtab.nochim,
    file.path(OUTPUTDIR, "Obj", paste0("seqtab.nochim_", G, ".rds"))
  )
  
  # Export sequence table without chimeras
  write.csv(
    seqtab.nochim,
    file.path(OUTPUTDIR, "Output", paste0("SeqTable_NoChim_", G, ".csv")),
    quote = FALSE
  )
  
  # Retrieve non-chimeric ASV sequences
  asv_seqs_nochim <- as.character(colnames(seqtab.nochim))
  
  # Retrieve original ASV identifiers
  asv_ids_nochim <- asv_map$ASV_ID[
    match(asv_seqs_nochim, asv_map$Sequence)
  ]
  
  # Check ASV identifiers
  stopifnot(!anyNA(asv_ids_nochim))
  
  # Build mapping NoChim
  asv_map_nochim <- data.frame(
    ASV_ID = asv_ids_nochim,
    Sequence = asv_seqs_nochim,
    stringsAsFactors = FALSE
  )
  
  # Export mapping NoChim
  write.table(
    asv_map_nochim,
    file.path(OUTPUTDIR, "Output", paste0("ASV_map_NoChim_", G, ".tsv")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  # Build FASTA NoChim
  fasta_lines_nochim <- if (length(asv_ids_nochim) > 0) {
    c(rbind(paste0(">", asv_ids_nochim), asv_seqs_nochim))
  } else {
    character(0)
  }
  
  # Export FASTA NoChim
  writeLines(
    fasta_lines_nochim,
    file.path(OUTPUTDIR, "Output", paste0("ASV_NoChim_", G, ".fasta"))
  )
  
  # Build sequence table NoChim with original ASV identifiers
  seqtab.nochim_ID <- seqtab.nochim
  colnames(seqtab.nochim_ID) <- asv_ids_nochim
  
  # Save RDS
  saveRDS(
    seqtab.nochim_ID,
    file.path(OUTPUTDIR, "Obj", paste0("seqtab.nochim_ASVID_", G, ".rds"))
  )
  
  # Export sequence table NoChim with ASV identifiers
  write.table(
    seqtab.nochim_ID,
    file.path(OUTPUTDIR, "Output", paste0("SeqTable_NoChim_ASVID_", G, ".tsv")),
    sep = "\t",
    quote = FALSE,
    row.names = TRUE,
    col.names = NA
  )
  
  # Summary
  cat(
    G,
    "| ASV before:", ncol(seqtab),
    "| ASV after:", ncol(seqtab.nochim),
    "| Chimeras:", ncol(seqtab) - ncol(seqtab.nochim),
    "| Reads retained:", round(100 * sum(seqtab.nochim) / sum(seqtab), 2), "%\n"
  )
}

### 9. Track reads through the pipeline ####
cat("9. Track reads through the pipeline\n")

# Function to count reads
getN <- function(x) sum(getUniques(x))

# Align 'out' rows to the kept samples
out_kept <- out[keep_idx, , drop = FALSE]
out_kept <- out_kept[keep_files, , drop = FALSE]
rownames(out_kept) <- sample.names

# Retrieve number of reads after chimera removal
NonChim <- numeric(length(sample.names))
names(NonChim) <- sample.names

for (G in names(SeqTables_NoChim)) {
  
  seqtab.nochim <- SeqTables_NoChim[[G]]
  
  NonChim[rownames(seqtab.nochim)] <- rowSums(seqtab.nochim)
}

# Check sample order
stopifnot(identical(names(dadaFs), sample.names))
stopifnot(identical(names(dadaRs), sample.names))
stopifnot(identical(names(mergers), sample.names))
stopifnot(identical(names(NonChim), sample.names))

# Build global tracking table
track <- data.frame(
  Group     = Group,
  input     = out_kept[, 1],
  filtered  = out_kept[, 2],
  denoisedF = sapply(dadaFs, getN),
  denoisedR = sapply(dadaRs, getN),
  merged    = sapply(mergers, function(x) sum(x$abundance)),
  nonchim   = NonChim,
  row.names = sample.names
)

# Export global tracking table
write.csv(
  track,
  file.path(OUTPUTDIR, "Output", "track.csv"),
  quote = FALSE
)

# Export tracking table for each group
for (G in unique(Group)) {
  
  track_group <- track[track$Group == G, , drop = FALSE]
  
  write.csv(
    track_group,
    file.path(OUTPUTDIR, "Output", paste0("track_", G, ".csv")),
    quote = FALSE
  )
}

# Summary of read counts by group
TrackSummary <- aggregate(
  cbind(input, filtered, denoisedF, denoisedR, merged, nonchim) ~ Group,
  data = track,
  FUN = sum
)

# Calculate retention rates (%)
TrackSummary$Filtering_pct <- 100 * TrackSummary$filtered / TrackSummary$input

TrackSummary$DenoisingF_pct <- 100 * TrackSummary$denoisedF / TrackSummary$filtered

TrackSummary$DenoisingR_pct <- 100 * TrackSummary$denoisedR / TrackSummary$filtered

TrackSummary$Merging_pct <- 100 * TrackSummary$merged /
  pmin(TrackSummary$denoisedF, TrackSummary$denoisedR)

TrackSummary$NoChim_pct <- 100 * TrackSummary$nonchim / TrackSummary$merged

TrackSummary$Total_pct <- 100 * TrackSummary$nonchim / TrackSummary$input

# Export summary
write.csv(
  TrackSummary,
  file.path(OUTPUTDIR, "Output", "TrackSummary.csv"),
  row.names = FALSE,
  quote = FALSE
)

# Print summary
print(TrackSummary)