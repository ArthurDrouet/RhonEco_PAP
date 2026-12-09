#!/usr/bin/env Rscript
#### DIAGNOSTIC DADA2 PIPELINE ####
# Date : 12/2026
# Lieu : Lyon, France
# Projet : RhonEco - MB_PAP_LTS_MultiTaxa (Pièges à sédiments)
# Auteur : Arthur DROUET
# Equipe : Johan PANSU (LEHNA, CNRS), Arthur DROUET (RIVERLY, INRAE),
# David EME (RIVERLY, INRAE), Maxime LOGEZ (RIVERLY, INRAE),
# Mathieu TOCABEN (LEHNA, CNRS)
# Objectif : choisir les paramètres DADA2 avant le processing ASV.
# Les filtrages des sections 4-6 sont effectués par dada2::filterAndTrim.
# ShortRead sert à lire/écrire les FASTQ et à décrire les reads, pas à filtrer.
# Documentation : https://benjjneb.github.io/dada2/tutorial.html

#### 0. Configuration ####
ROOT <- "c:/Users/adrouet/Documents/RhonEco/MB_PAP_LTS_MultiTaxa"
setwd(ROOT)
Data <- "Raw_Data" # ou Raw_MiniData
WORKDIR <- file.path("Results", "2.Traitement_de_données", Data)
RAWDATA <- file.path("Data", Data)
INPUTDIR <- file.path(WORKDIR, "1_Preprocessing", "A_E1Tags_E2Primers", "RemovePrimer")
# Nouveau dossier pour ne pas écraser les résultats des simulations précédentes.
OUTPUTDIR <- file.path(WORKDIR, "2_ProcessingASV", "DiagASV", "A_E1Tags_E2Primers_DADA2")
for (Folder in c("Obj", "Figure", "Output", "Log", "Subset")) {
  dir.create(file.path(OUTPUTDIR, Folder), recursive = TRUE, showWarnings = FALSE)
}
library(dada2)
library(ShortRead)
library(ggplot2)
library(dplyr)
library(patchwork)
# Mode séquentiel : évite les problèmes de processus sous Windows.
BiocParallel::register(BiocParallel::SerialParam())

# Paramètres d'échantillonnage
Quick <- FALSE # TRUE : petit test de fonctionnement. FALSE : diagnostic plus approfondi.
N_files <- if (Quick) 3 else 50
N_reads <- if (Quick) 1000 else 10000
Seed <- 42

MinReads <- 10 # exclusion des réplicats <= 10 reads pour les diagnostics uniquement
RunLength <- TRUE
RunQuality <- FALSE
RunFullValidation <- FALSE # activer après lecture des résultats, section 8
FullValidation_files <- 10

# Filtres maintenus constants dans les sections 4-6.
# Ils sont volontairement identiques aux candidats du pipeline de production.
MinLen <- 20 # Éliminer les reads de longueur nulle ou inférieure à 20 bp
TruncQ <- 2 #par default
MaxN <- 0 #par default
RmPhiX <- TRUE #par default

Colors <- c(DB_DIA="#F39C12", RH_DIA="#D73027", RH_INSE="#1A9850", RH_FISH="#4575B4")
Groups <- names(Colors)

# Grille resserrée grâce aux résultats du diagnostic exploratoire précédent.
TruncLen_values <- c(0, 130, 135, 140, 143, 145, 147, 150)
MaxEE_values <- c(0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 5)
JointEE <- c(0.5, 1, 2, 4, 5)

# TRUE : toutes les combinaisons F/R (beaucoup plus coûteux).
FullJointGrid <- FALSE

LOGFILE <- file.path(OUTPUTDIR, "Log", "DiagForDada2.log")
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

log_msg("0. Configuration | dada2", as.character(packageVersion("dada2")), "| Quick:", Quick)
log_msg("N_files:", N_files, "N_reads:", N_reads, "Seed:", Seed,
        "minLen:", MinLen, "truncQ:", TruncQ, "maxN:", MaxN, "rm.phix:", RmPhiX)
writeLines(capture.output(sessionInfo()), file.path(OUTPUTDIR,"Log","SessionInfo.txt"))

#### 1. Identification des échantillons ####
log_msg("1. Identification des échantillons")
fnFs <- sort(list.files(INPUTDIR, pattern="_R1_RemovePrimer\\.fastq(\\.gz)?$", full.names=TRUE))
fnRs <- sort(list.files(INPUTDIR, pattern="_R2_RemovePrimer\\.fastq(\\.gz)?$", full.names=TRUE))
sample.names <- sub("_R1_RemovePrimer\\.fastq(\\.gz)?$", "", basename(fnFs))
sample.names_R <- sub("_R2_RemovePrimer\\.fastq(\\.gz)?$", "", basename(fnRs))

stopifnot(length(fnFs)>0, !anyDuplicated(sample.names), !anyDuplicated(sample.names_R),
          setequal(sample.names, sample.names_R))

# Appariement explicite par nom, plutôt que de supposer que le tri suffit.
fnRs <- fnRs[match(sample.names, sample.names_R)]
log_msg("Samples detected:", length(sample.names))

#### 2. Statistiques des reads ####
log_msg("2. Statistiques des reads")
Count_F <- countFastq(fnFs)
Count_R <- countFastq(fnRs)
stopifnot(nrow(Count_F)==length(fnFs), nrow(Count_R)==length(fnRs))
ReadStats <- data.frame(Sample=sample.names, Forward=Count_F$records, Reverse=Count_R$records,
                        File_F=fnFs, File_R=fnRs)
ReadStats$Project <- substr(ReadStats$Sample,1,2)
ReadStats$Project[ReadStats$Project=="Po"] <- "DB" # convention du script original
ReadStats$Taxon <- NA_character_
ReadStats$Taxon[grepl("_FISH_",ReadStats$Sample)] <- "FISH"
ReadStats$Taxon[grepl("_INSE_",ReadStats$Sample)] <- "INSE"
ReadStats$Taxon[grepl("_DIA_",ReadStats$Sample)] <- "DIA"
ReadStats$Taxon[ReadStats$Project=="DB"] <- "DIA"
ReadStats$Replicate <- sub(".*_", "", ReadStats$Sample)
ReadStats$Group <- paste(ReadStats$Project,ReadStats$Taxon,sep="_")
stopifnot(all(ReadStats$Group %in% Groups), all(ReadStats$Replicate %in% c("A","B","C")))
stopifnot(all(ReadStats$Forward==ReadStats$Reverse))
ReadStats$Valid <- ReadStats$Forward>MinReads & ReadStats$Reverse>MinReads
Export(ReadStats,"ReadStats_all")
log_msg("Post-preprocessing total F/R:", sum(ReadStats$Forward), sum(ReadStats$Reverse))
log_msg("PCR replicates retained:",sum(ReadStats$Valid),"removed:",sum(!ReadStats$Valid))
# Conserver aussi les échantillons exclus dans le bilan de séquençage.
ReadStats_all <- ReadStats
ReadStats <- ReadStats[ReadStats$Valid, ,drop=FALSE]
stopifnot(all(Groups %in% ReadStats$Group))
fnFs <- ReadStats$File_F; fnRs <- ReadStats$File_R; sample.names <- ReadStats$Sample
Export(ReadStats,"ReadStats_retained")
DepthSummary <- function(df, keys) {
  df %>% group_by(across(all_of(keys))) %>% summarise(
    N_PCR=n(), Total_F=sum(Forward), Min_F=min(Forward), Mean_F=mean(Forward),
    Median_F=median(Forward), Max_F=max(Forward), Total_R=sum(Reverse),
    Min_R=min(Reverse), Mean_R=mean(Reverse), Median_R=median(Reverse), Max_R=max(Reverse), .groups="drop")
}
for (Keys in list("Project",c("Project","Taxon"),c("Project","Taxon","Replicate"))) {
  Export(DepthSummary(ReadStats_all, Keys),paste0("Depth_all_",paste(Keys,collapse="_")))
  Export(DepthSummary(ReadStats, Keys),paste0("Depth_retained_",paste(Keys,collapse="_")))
}
# Distribution exacte des longueurs post-Cutadapt, fichier par fichier, par blocs.
if (RunLength) {
  LengthList <- list(); k <- 0L
  for (i in seq_len(nrow(ReadStats))) {
    for (Direction in c("Forward","Reverse")) {
      File <- if (Direction=="Forward") fnFs[i] else fnRs[i]
      Stream <- FastqStreamer(File,n=100000L)
      repeat {
        Fq <- yield(Stream)
        if (length(Fq)==0L) break
        Tab <- table(width(sread(Fq)))
        k <- k+1L
        LengthList[[k]] <- data.frame(Group=ReadStats$Group[i],Direction=Direction,
                                      Length=as.integer(names(Tab)),Count=as.numeric(Tab))
      }
      close(Stream)
    }
  }
  LengthDist <- bind_rows(LengthList) %>% group_by(Group,Direction,Length) %>%
    summarise(Count=sum(Count),.groups="drop") %>% group_by(Group,Direction) %>%
    mutate(Percent=100*Count/sum(Count)) %>% ungroup()
  Export(LengthDist,"LengthDist")
  P_Length <- ggplot(filter(LengthDist,Percent>=0.1),aes(Length,Percent,fill=Group))+
    geom_col(width=.8)+facet_wrap(~Group+Direction,ncol=2,scales="free_x")+
    scale_fill_manual(values=Colors)+scale_x_continuous(breaks=scales::breaks_width(2),expand=expansion(add=5))+
    labs(title="Read length distribution after preprocessing",x="Read length (bp)",y="Reads (%)",
         caption="Displayed lengths represent at least 0.1% of reads in each panel")+theme_bw()+theme(legend.position="none")
  SavePlot(P_Length,"01_ReadLength_Distribution",12,12)
  rm(LengthList)
}

#### 3. Sous-échantillonnage commun et profils de qualité ####

log_msg("3. Sous-échantillonnage et profils de qualité")

# Fonction de lecture des N premiers reads
ReadFirst <- function(File, n) {
  Stream <- FastqStreamer(File, n = n)
  on.exit(close(Stream))
  yield(Stream)
}

# Fonction de récupération des identifiants des reads
ReadID <- function(fq) {
  sub("/[12]$", "", sub("[[:space:]].*$", "", as.character(id(fq))))
}

set.seed(Seed)
SubsetList <- list()

for (Group in Groups) {
  
  # Sélection aléatoire des réplicats PCR
  idx <- which(ReadStats$Group == Group)
  idx <- idx[sample.int(length(idx), size = min(N_files, length(idx)))]
  
  for (i in idx) {
    
    # Lecture des FASTQ Forward et Reverse
    Fq_F <- ReadFirst(fnFs[i], N_reads)
    Fq_R <- ReadFirst(fnRs[i], N_reads)
    
    # Vérification de l'appariement
    stopifnot(
      length(Fq_F) == length(Fq_R),
      identical(ReadID(Fq_F), ReadID(Fq_R))
    )
    
    if (!length(Fq_F)) next
    
    # Définition des chemins de sortie
    prefix <- paste0(sprintf("%05d", i), "_", ReadStats$Sample[i])
    
    outF <- file.path(OUTPUTDIR, "Subset", paste0(prefix, "_F.fastq.gz"))
    outR <- file.path(OUTPUTDIR, "Subset", paste0(prefix, "_R.fastq.gz"))
    
    # Suppression des fichiers s'ils existent déjà
    unlink(c(outF, outR))
    
    # Écriture des nouveaux FASTQ
    writeFastq(Fq_F, outF, mode = "w", compress = TRUE)
    writeFastq(Fq_R, outR, mode = "w", compress = TRUE)
    
    # Enregistrement des informations
    SubsetList[[length(SubsetList) + 1L]] <- data.frame(
      Group = Group,
      Sample = ReadStats$Sample[i],
      File_F = outF,
      File_R = outR,
      N_Total = length(Fq_F),
      Bases_F = sum(width(sread(Fq_F))),
      Bases_R = sum(width(sread(Fq_R)))
    )
    
    # Affichage de la progression
    log_msg(Group, "|", ReadStats$Sample[i],
            "| Pairs:", length(Fq_F))
  }
}
Subset <- bind_rows(SubsetList)
stopifnot(all(Groups %in% Subset$Group))
Export(Subset,"Subset_manifest")
# Mesure des qualités : aucune sélection de reads dans cette fonction.
Measure <- function(Fq) {
  L <- width(sread(Fq)); N <- length(L)
  if (!N || !sum(L)) return(list(Bases=sum(L),Qsum=0,EEsum=0,EE=numeric(0)))
  Q <- as(quality(Fq),"matrix")
  # Les positions au-delà de la longueur réelle sont ignorées explicitement.
  valid <- outer(L,seq_len(ncol(Q)),`>=`)
  stopifnot(!anyNA(Q[valid]))
  Q[!valid] <- NA_real_
  EE <- rowSums(10^(-Q/10),na.rm=TRUE)
  list(Bases=sum(L),Qsum=sum(Q,na.rm=TRUE),EEsum=sum(EE),EE=EE)
}
if (RunQuality) {
  QualityPlots <- list()
  for (Group in Groups) {
    S <- Subset[Subset$Group==Group,,drop=FALSE]
    for (Direction in c("Forward","Reverse")) {
      Files <- if (Direction=="Forward") S$File_F else S$File_R
      # Les fichiers sont déjà limités à N_reads.
      QualityPlots[[length(QualityPlots)+1L]] <- dada2::plotQualityProfile(Files,aggregate=TRUE,n=N_reads)+
        ggtitle(paste(Group,Direction,sep=" | "))+theme_bw()
    }
  }
  QualityProfile <- wrap_plots(QualityPlots,ncol=2)+plot_annotation(title="Read quality profiles after preprocessing")
  SavePlot(QualityProfile,"02_QualityProfiles",12,14)
}
# Distribution des EE initiales (description, pas simulation de filtrage).
EEList <- list()
for (i in seq_len(nrow(Subset))) {
  for (Direction in c("Forward","Reverse")) {
    File <- if (Direction=="Forward") Subset$File_F[i] else Subset$File_R[i]
    Fq <- readFastq(File); L <- width(sread(Fq)); M <- Measure(Fq)
    if (sum(L)>0) {
      EEList[[length(EEList)+1L]] <- data.frame(Group=Subset$Group[i],Direction=Direction,
                                                Sample=Subset$Sample[i],Length=L[L>0],EE=M$EE[L>0])
    }
  }
}
EEStats <- bind_rows(EEList); rm(EEList)
EESummary <- EEStats %>% group_by(Group,Direction) %>% summarise(N_Reads=n(),MeanEE=mean(EE),
                                                                 MedianEE=median(EE),Q95_EE=quantile(EE,.95),Q99_EE=quantile(EE,.99),MaxEE=max(EE),.groups="drop")
Export(EESummary,"EE_Summary")
EEDist <- EEStats %>% mutate(Bin=floor(EE/.05)*.05+.025) %>% count(Group,Direction,Bin,name="Count") %>%
  group_by(Group,Direction) %>% mutate(Percent=100*Count/sum(Count)) %>% ungroup()
P_EE_Dist <- ggplot(EEDist,aes(Bin,Percent,fill=Group))+geom_col(width=.05)+facet_grid(Group~Direction)+
  scale_fill_manual(values=Colors)+coord_cartesian(xlim=c(0,5))+theme_bw()+theme(legend.position="none")+
  labs(title="Expected Errors before filtering",x="Expected Errors per read",y="Reads (%)")
SavePlot(P_EE_Dist,"04_EE_Distribution",12,14)
rm(EEStats)

# Fonction commune : véritable filtrage DADA2, avec fichiers temporaires.
# En mode single-end : un seul fichier. En paired-end : les deux fichiers.
# Ne jamais assimiler une erreur quelconque à une rétention de zéro.
RunFilter <- function(F, R=NULL, trunc=0, ee=Inf, measure=FALSE, minlen=MinLen, keep=FALSE) {
  outdir <- tempfile("dada2_diag_"); dir.create(outdir)
  if (!keep) on.exit(unlink(outdir,recursive=TRUE),add=TRUE)
  outF <- file.path(outdir,"F.fastq.gz"); outR <- file.path(outdir,"R.fastq.gz")
  args <- list(fwd=F,filt=outF,truncLen=trunc,maxEE=ee,truncQ=TruncQ,
               minLen=minlen,maxN=MaxN,rm.phix=RmPhiX,multithread=FALSE,compress=TRUE,verbose=FALSE)
  if (!is.null(R)) { args$rev <- R; args$filt.rev <- outR; args$matchIDs <- FALSE }
  # Les identifiants F/R ont déjà été vérifiés lors de la création du sous-échantillon.
  # DADA2 peut avertir que tous les reads ont été éliminés ; le tableau indique alors zéro.
  Track <- withCallingHandlers(do.call(dada2::filterAndTrim,args),warning=function(w) {
    if (grepl("filter removed all reads|no reads pass|no reads passed",conditionMessage(w),ignore.case=TRUE))
      invokeRestart("muffleWarning")
  })
  stopifnot(is.matrix(Track) || is.data.frame(Track),nrow(Track)==1L)
  N_in <- as.numeric(Track[1,"reads.in"]); N_out <- as.numeric(Track[1,"reads.out"])
  Result <- list(N_Total=N_in,N_Retained=N_out,File_F=outF,File_R=outR,Dir=outdir)
  if (measure) {
    M <- if (N_out>0) Measure(readFastq(outF)) else list(Bases=0,Qsum=0,EEsum=0)
    Result$Bases <- M$Bases; Result$Qsum <- M$Qsum; Result$EEsum <- M$EEsum
  }
  Result
}

# Diagnostic individuel : DADA2 décide quels reads passent, ShortRead décrit les sorties.
Individual <- function(mode) {
  Rows <- list()
  for (i in seq_len(nrow(Subset))) {
    S <- Subset[i,]; Group <- S$Group
    if (mode=="truncLen" && Group=="RH_FISH") next
    log_msg(mode,Group,S$Sample,i,"/",nrow(Subset))
    for (Direction in c("Forward","Reverse")) {
      File <- if (Direction=="Forward") S$File_F else S$File_R
      Bases <- if (Direction=="Forward") S$Bases_F else S$Bases_R
      Values <- if (mode=="truncLen") TruncLen_values else MaxEE_values
      for (Value in Values) {
        # Un paramètre varie, l'autre est désactivé ; autres filtres constants.
        t <- if (mode=="truncLen") Value else 0
        e <- if (mode=="maxEE") Value else Inf
        A <- RunFilter(File,trunc=t,ee=e,measure=TRUE)
        stopifnot(A$N_Total==S$N_Total)
        Rows[[length(Rows)+1L]] <- data.frame(Group=Group,Sample=S$Sample,Direction=Direction,
                                              Value=Value,N_Total=A$N_Total,N_Retained=A$N_Retained,N_Bases=Bases,
                                              N_Bases_Retained=A$Bases,Qsum=A$Qsum,EEsum=A$EEsum,
                                              Percent=100*A$N_Retained/A$N_Total)
      }
    }
  }
  bind_rows(Rows)
}
SummariseIndividual <- function(x) {
  x %>% group_by(Group,Direction,Value) %>% summarise(Total_Reads=sum(N_Total),
                                                      Retained_Reads=sum(N_Retained),Percent=100*sum(N_Retained)/sum(N_Total),
                                                      BasePercent=100*sum(N_Bases_Retained)/sum(N_Bases),
                                                      MeanQual=if(sum(N_Bases_Retained)>0) sum(Qsum)/sum(N_Bases_Retained) else NA_real_,
                                                      MeanEE=if(sum(N_Retained)>0) sum(EEsum)/sum(N_Retained) else NA_real_,.groups="drop")
}
FourPlots <- function(x, mode) {
  if(mode=="truncLen") x <- x[x$Value>0,,drop=FALSE]
  Xlabel <- if(mode=="truncLen") "truncLen (bp)" else "maxEE"
  p <- ggplot(x,aes(Value,color=Group,linetype=Direction))+scale_color_manual(values=Colors)+theme_bw()+labs(x=Xlabel)
  p1 <- p+geom_line(aes(y=Percent))+labs(title="Read retention",y="Retained reads (%)")
  p2 <- p+geom_line(aes(y=BasePercent))+labs(title="Nucleotide retention",y="Retained nucleotides (%)")
  p3 <- p+geom_line(aes(y=MeanQual))+labs(title="Mean quality after filtering",y="Mean Phred score")
  p4 <- p+geom_line(aes(y=MeanEE))+labs(title="Expected Errors after filtering",y="Mean EE per read")
  ((p1|p2)/(p3|p4)+plot_layout(guides="collect")+plot_annotation(title=paste("DADA2 -",mode,"diagnostic"),
                                                                 subtitle=paste("Actual filterAndTrim |",N_files,"files/group max |",N_reads,"reads/file max"))) & theme(legend.position="bottom")
}

#### 4. Diagnostic truncLen ####
log_msg("4. Diagnostic truncLen - DADA2 single-end")
TruncStats <- Individual("truncLen")
TruncSummary <- SummariseIndividual(TruncStats)
TruncLenProfile <- FourPlots(TruncSummary,"truncLen")
names(TruncStats)[names(TruncStats)=="Value"] <- "TruncLen"
names(TruncSummary)[names(TruncSummary)=="Value"] <- "TruncLen"
Export(TruncStats,"TruncLen_Stats"); Export(TruncSummary,"TruncLen_Summary")
SavePlot(TruncLenProfile,"03_TruncLen_Diagnostic")

#### 5. Diagnostic maxEE ####
log_msg("5. Diagnostic maxEE - DADA2 single-end")
MaxEEStats <- Individual("maxEE")
MaxEESummary <- SummariseIndividual(MaxEEStats)
MaxEEProfile <- FourPlots(MaxEESummary,"maxEE")
names(MaxEEStats)[names(MaxEEStats)=="Value"] <- "MaxEE"
names(MaxEESummary)[names(MaxEESummary)=="Value"] <- "MaxEE"
Export(MaxEEStats,"MaxEE_Stats"); Export(MaxEESummary,"MaxEE_Summary")
SavePlot(MaxEEProfile,"05_MaxEE_Diagnostic")

#### 6. Diagnostic conjoint truncLen / maxEE ####
log_msg("6. Diagnostic conjoint - DADA2 paired-end")
# Grille par groupe. Les combinaisons sont réellement exécutées en paired-end.
# Mode réduit : toutes les longueurs à EE 2/2 ; tous les seuils EE à longueur
# maximale et sans troncature ; seuils identiques F/R pour toutes les longueurs.
# Il ne s'agit pas d'une extrapolation aux combinaisons non testées.
Grid <- function(Group) {
  F <- if(Group=="RH_FISH") 0 else c(0,130,140,147)
  R <- if(Group=="RH_FISH") 0 else if(Group=="RH_INSE") c(0,130,140,147) else c(0,130,140,143)
  A <- expand.grid(TruncLen_F=F,TruncLen_R=R,MaxEE_F=JointEE,MaxEE_R=JointEE)
  if (!FullJointGrid) {
    A <- A[(A$MaxEE_F==A$MaxEE_R) |
             (A$TruncLen_F==0 & A$TruncLen_R==0) |
             (A$TruncLen_F==max(F) & A$TruncLen_R==max(R)),,drop=FALSE]
  }
  A
}
JointList <- list()
for (Group in Groups) {
  S <- Subset[Subset$Group==Group,,drop=FALSE]; G <- Grid(Group)
  log_msg(Group,"combinations:",nrow(G),"PCR replicates:",nrow(S))
  for (j in seq_len(nrow(G))) {
    P <- G[j,]
    log_msg(Group,"combination",j,"/",nrow(G),"trunc",P$TruncLen_F,P$TruncLen_R,"EE",P$MaxEE_F,P$MaxEE_R)
    for (i in seq_len(nrow(S))) {
      A <- RunFilter(S$File_F[i],S$File_R[i],trunc=c(P$TruncLen_F,P$TruncLen_R),ee=c(P$MaxEE_F,P$MaxEE_R))
      stopifnot(A$N_Total==S$N_Total[i])
      JointList[[length(JointList)+1L]] <- data.frame(Group=Group,Sample=S$Sample[i],P,
                                                      N_Total=A$N_Total,N_Retained=A$N_Retained,Percent=100*A$N_Retained/A$N_Total)
    }
  }
  # Sauvegarde progressive par groupe.
  saveRDS(bind_rows(JointList),file.path(OUTPUTDIR,"Obj","JointStats_progress.rds"))
}
JointStats <- bind_rows(JointList)
JointSummary <- JointStats %>% group_by(Group,TruncLen_F,TruncLen_R,MaxEE_F,MaxEE_R) %>%
  summarise(Total_Pairs=sum(N_Total),Retained_Pairs=sum(N_Retained),Median_PCR=median(Percent),
            Q05_PCR=quantile(Percent,.05),Retention=100*sum(N_Retained)/sum(N_Total),.groups="drop") %>% rename(Percent=Retention)
Export(JointStats,"Joint_Stats"); Export(JointSummary,"Joint_Summary")
saveRDS(JointStats,file.path(OUTPUTDIR,"Obj","JointStats.rds"))
HeatScale <- function(limits=c(0,100)) scale_fill_gradientn(colors=c("#D73027","#FDAE61","#FFFFBF","#A6D96A","#1A9850"),limits=limits,oob=scales::squish)
P_Joint1 <- ggplot(filter(JointSummary,MaxEE_F==2,MaxEE_R==2,Group!="RH_FISH"),
                   aes(factor(TruncLen_F),factor(TruncLen_R),fill=Percent))+geom_tile(color="white")+geom_text(aes(label=round(Percent,1)),size=3)+
  facet_wrap(~Group,ncol=3,scales="free_y")+HeatScale(c(90,100))+theme_bw()+
  labs(title="Actual DADA2 paired retention - truncLen",subtitle="maxEE = 2/2; values below 90% use the lowest color",x="truncLen F",y="truncLen R",fill="Retention (%)")
P_Joint2 <- ggplot(filter(JointSummary,TruncLen_F==0,TruncLen_R==0),aes(factor(MaxEE_F),factor(MaxEE_R),fill=Percent))+
  geom_tile(color="white")+geom_text(aes(label=round(Percent,1)),size=3)+facet_wrap(~Group,ncol=2)+HeatScale(c(90,100))+theme_bw()+
  labs(title="Actual DADA2 paired retention - maxEE",subtitle="No fixed truncation; values below 90% use the lowest color",x="maxEE F",y="maxEE R",fill="Retention (%)")
P_Joint3 <- ggplot(filter(JointSummary,MaxEE_F==MaxEE_R,Group!="RH_FISH"),aes(factor(TruncLen_F),factor(MaxEE_F),fill=Percent))+
  geom_tile(color="white")+facet_wrap(~Group+TruncLen_R,ncol=4,scales="free_x")+HeatScale()+theme_bw()+
  labs(title="Actual DADA2 combined diagnostic",subtitle="Equal maxEE F/R; panels show group and truncLen R",x="truncLen F",y="maxEE",fill="Retention (%)")
P_Var <- ggplot(filter(JointStats,TruncLen_F==0,TruncLen_R==0,MaxEE_F==MaxEE_R),aes(factor(MaxEE_F),Percent,fill=Group))+
  geom_boxplot()+facet_wrap(~Group,ncol=2)+scale_fill_manual(values=Colors)+theme_bw()+theme(legend.position="none")+
  labs(title="Retention between PCR replicates",x="maxEE F/R",y="Retained pairs (%)")
SavePlot(P_Joint1,"06_Joint_TruncLen",14,6); SavePlot(P_Joint2,"07_Joint_MaxEE",12,10)
SavePlot(P_Joint3,"08_Joint_TruncLen_MaxEE",16,10); SavePlot(P_Var,"09_Joint_Variability",12,8)

#### 7. Diagnostic minLen (FISH) ####
log_msg("7. Diagnostic minLen FISH - DADA2 paired-end")
# Valeurs exploratoires, pas une définition de la longueur biologique de FISH.
MinLen_values <- c(50,55,60,61,62,63,64,65,66,67,68,69,70)
Fish <- Subset[Subset$Group=="RH_FISH",,drop=FALSE]
MinRows <- list()
for (L in MinLen_values) {
  for (i in seq_len(nrow(Fish))) {
    A <- RunFilter(Fish$File_F[i],Fish$File_R[i],trunc=c(0,0),ee=c(1,1),minlen=L)
    MinRows[[length(MinRows)+1L]] <- data.frame(Sample=Fish$Sample[i],MinLen=L,N_Total=A$N_Total,N_Retained=A$N_Retained)
  }
}
MinLenStats <- bind_rows(MinRows)
MinLenSummary <- MinLenStats %>% group_by(MinLen) %>% summarise(Percent=100*sum(N_Retained)/sum(N_Total),.groups="drop")
Export(MinLenStats,"FISH_MinLen_Stats"); Export(MinLenSummary,"FISH_MinLen_Summary")
SavePlot(ggplot(MinLenSummary,aes(MinLen,Percent))+geom_line(color=Colors["RH_FISH"])+geom_point()+theme_bw()+
           labs(title="FISH - actual DADA2 minLen diagnostic",y="Retained pairs (%)"),"10_FISH_MinLen",8,5)

#### 8. Validation ASV et diagnostic minOverlap (optionnel) ####
# Utilise les fichiers post-Cutadapt complets, sur quelques réplicats.
# Ne pas interpréter le nombre d'ASV de ce sous-ensemble comme la richesse totale.
# Ces scénarios sont des candidats ; pas un optimum automatique.
Scenarios <- data.frame(Group=rep(Groups,each=3),Scenario=rep(c("Strict","Intermediate","Permissive"),4),
                        TruncLen_F=0,TruncLen_R=0,MaxEE_F=c(1,2,5,1,2,5,.5,1,2,.5,1,2),
                        MaxEE_R=c(2,4,5,2,4,5,1,2,4,.5,1,2))
Export(Scenarios,"Validation_scenarios")
if (RunFullValidation) {
  log_msg("8. Validation ASV DADA2")
  ValidationRows <- list()
  set.seed(Seed)
  for (Group in Groups) {
    # Même ensemble de réplicats pour les trois scénarios.
    S <- ReadStats[ReadStats$Group==Group,,drop=FALSE]
    S <- S[sample(seq_len(nrow(S)),min(FullValidation_files,nrow(S))),,drop=FALSE]
    for (j in which(Scenarios$Group==Group)) {
      P <- Scenarios[j,]; log_msg("Validation",Group,P$Scenario)
      D <- file.path(OUTPUTDIR,"Validation",Group,P$Scenario); dir.create(D,recursive=TRUE,showWarnings=FALSE)
      filtF <- file.path(D,paste0(S$Sample,"_F.fastq.gz")); filtR <- file.path(D,paste0(S$Sample,"_R.fastq.gz"))
      Track <- dada2::filterAndTrim(S$File_F,filtF,S$File_R,filtR,truncLen=c(P$TruncLen_F,P$TruncLen_R),
                                    maxEE=c(P$MaxEE_F,P$MaxEE_R),minLen=MinLen,truncQ=TruncQ,maxN=MaxN,rm.phix=RmPhiX,multithread=FALSE)
      keep <- Track[,"reads.out"]>0
      if (!any(keep)) { log_msg("No reads retained:",Group,P$Scenario); next }
      filtF <- filtF[keep]; filtR <- filtR[keep]; names(filtF) <- names(filtR) <- S$Sample[keep]
      errF <- dada2::learnErrors(filtF,multithread=FALSE); errR <- dada2::learnErrors(filtR,multithread=FALSE)
      derepF <- lapply(filtF,dada2::derepFastq); derepR <- lapply(filtR,dada2::derepFastq)
      dadaF <- dada2::dada(derepF,err=errF,multithread=FALSE); dadaR <- dada2::dada(derepR,err=errR,multithread=FALSE)
      saveRDS(list(errF=errF,errR=errR),file.path(D,"ErrorModels.rds"))
      SavePlot(dada2::plotErrors(errF,nominalQ=TRUE),paste0("Errors_",Group,"_",P$Scenario,"_F"),10,8)
      SavePlot(dada2::plotErrors(errR,nominalQ=TRUE),paste0("Errors_",Group,"_",P$Scenario,"_R"),10,8)
      for (Overlap in c(8,12,20,30)) {
        merged <- dada2::mergePairs(dadaF,derepF,dadaR,derepR,minOverlap=Overlap,maxMismatch=0)
        mergedN <- vapply(merged,function(x) sum(x$abundance),numeric(1))
        if (sum(mergedN)>0) {
          seqtab <- dada2::makeSequenceTable(merged)
          nonchim <- dada2::removeBimeraDenovo(seqtab,method="consensus",multithread=FALSE)
          nASV <- ncol(seqtab); nASV_nonchim <- ncol(nonchim); nNonchim <- sum(nonchim)
          saveRDS(nonchim,file.path(D,paste0("Seqtab_nonchim_overlap",Overlap,".rds")))
        } else { nASV <- 0; nASV_nonchim <- 0; nNonchim <- 0 }
        ValidationRows[[length(ValidationRows)+1L]] <- data.frame(Group=Group,Scenario=P$Scenario,
                                                                  MinOverlap=Overlap,Input=sum(Track[,"reads.in"]),Filtered=sum(Track[,"reads.out"]),Merged=sum(mergedN),
                                                                  Nonchim=nNonchim,ASV=nASV,ASV_nonchim=nASV_nonchim)
      }
      rm(dadaF,dadaR,derepF,derepR,errF,errR)
    }
  }
  Validation <- bind_rows(ValidationRows); Export(Validation,"Full_DADA2_Validation")
}

#### 9. Synthèse des paramètres ####
log_msg("9. Synthèse des paramètres")
# Les candidats sont présentés, pas sélectionnés uniquement sur la rétention.
Candidates <- JointSummary %>% filter(TruncLen_F==0,TruncLen_R==0) %>%
  arrange(Group,desc(Percent),MaxEE_F+MaxEE_R)
Export(Candidates,"Joint_Candidates_no_truncation")
Targets <- bind_rows(lapply(c(95,97,99,99.5),function(Target) {
  Candidates %>% filter(Percent>=Target) %>% group_by(Group) %>%
    mutate(Target=Target,EE_sum=MaxEE_F+MaxEE_R) %>% arrange(EE_sum,desc(Q05_PCR),desc(Percent),.by_group=TRUE) %>% slice_head(n=1) %>% ungroup()
}))
Export(Targets,"Retention_targets")
# Un objectif absent du tableau n'a pas été atteint sur la grille testée.
# DIA : conserver des paramètres communs DB/RH lors du choix final.
# Le choix définitif doit tenir compte de la fusion, des chimères, des contrôles
# et de la reproductibilité entre PCR, pas uniquement du pourcentage retenu.
log_msg("Diagnostic completed. Results:",normalizePath(OUTPUTDIR))
