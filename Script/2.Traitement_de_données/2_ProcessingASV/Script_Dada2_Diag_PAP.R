#!/usr/bin/env Rscript
# RhonEco - MB_PAP_LTS_MultiTaxa | Diagnostic DADA2
# Arthur DROUET | 12/2026
suppressPackageStartupMessages({library(ShortRead); library(ggplot2); library(dada2)})

ROOT <- '/beegfs/home/adrouet/RHONECO/MB_PAP_LTS_MultiTaxa'
DATA <- 'Raw_Data'
PRE <- '1_Preprocessing_E1Tags_E2Primers_A'
BASE <- file.path(ROOT,'Results/2.Traitement_de_données',DATA)
INDIR <- file.path(BASE,PRE,'RemovePrimer')
OUT <- file.path(BASE,'2_ProcessingASV','Dada2_Diag')
N_READS <- 5000L # first paired reads per PCR replicate, not random
CORES <- max(1L, as.integer(Sys.getenv('SLURM_CPUS_PER_TASK','4')))
EE <- c(0.5,1,1.5,2,3,4,5)
OV <- c(8,12,16,20,25,30,40)
MINLEN <- 20L
TRUNCQ <- 2L
# Hypothetical insert lengths excluding primers; replace with reference lengths.
AMP <- list(DIA=c(174,194,214), INSE=c(175,195,215), FISH=c(92,102,112))
GRID <- list(DIA=list(F=c(0,seq(100,145,5),148),R=c(0,seq(100,140,5),144)),
             INSE=list(F=c(0,seq(100,145,5),148),R=c(0,seq(100,145,5),147)),
             FISH=list(F=c(0,60,70,80,90,95,100,105,110),R=c(0,60,70,80,90,95,100,105,110)))
# Optional real DADA2 pilot, one candidate per marker per run.
RUN_PILOT <- FALSE
PILOT <- list(DIA=c(130,130,2,2),INSE=c(130,130,2,2),FISH=c(0,0,2,2))

if (!dir.exists(INDIR)) stop('Missing input: ', INDIR)
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
F <- sort(list.files(INDIR,pattern='_R1_RemovePrimer\\.fastq(\\.gz)?$',full.names=TRUE))
R <- sort(list.files(INDIR,pattern='_R2_RemovePrimer\\.fastq(\\.gz)?$',full.names=TRUE))
id <- function(x,d) sub(paste0('_',d,'_RemovePrimer\\.fastq(\\.gz)?$'),'',basename(x))
stopifnot(length(F)>0,!anyDuplicated(id(F,'R1')),!anyDuplicated(id(R,'R2')),setequal(id(F,'R1'),id(R,'R2')))
R <- R[match(id(F,'R1'),id(R,'R2'))]
meta <- data.frame(ID=id(F,'R1'),F=F,R=R,stringsAsFactors=FALSE)
stopifnot(all(grepl('_[ABC]$',meta$ID)))
rh <- grepl('^RH',meta$ID)
stopifnot(all(grepl('_(DIA|INSE|FISH)_[ABC]$',meta$ID[rh])))
meta$Taxon <- 'DIA'
meta$Taxon[rh] <- sub('^.*_(DIA|INSE|FISH)_[ABC]$','\\1',meta$ID[rh])
meta$Replicate <- sub('^.*_([ABC])$','\\1',meta$ID)
meta$Sample <- ifelse(rh,sub('_(DIA|INSE|FISH)_[ABC]$','',meta$ID),sub('_[ABC]$','',meta$ID))
read_sub <- function(p){s <- FastqStreamer(p,n=N_READS);on.exit(close(s));yield(s)}
read_pair <- function(i){
 f <- read_sub(meta$F[i]);r <- read_sub(meta$R[i]);
 norm <- function(x) sub('/[12]$','',sub('[[:space:]].*$','',as.character(id_fast(x))))
 stopifnot(length(f)==length(r),identical(norm(f),norm(r)));list(f=f,r=r)
}
id_fast <- function(x) ShortRead::id(x)
# Calculate effective lengths and EE after truncQ, and reject Ns in retained prefix.
metrics <- function(fq,grid){
 len <- width(sread(fq)); q <- as(quality(fq),'matrix'); n <- length(len); k <- ncol(q)
 seqs <- as.character(sread(fq)); firstN <- as.numeric(regexpr('N',seqs,fixed=TRUE)); firstN[firstN<0] <- Inf
 # For Ns anywhere in prefix, first N position is sufficient.
 low <- q <= TRUNCQ; low[is.na(low)] <- TRUE
 firstLow <- max.col(low,ties.method='first'); firstLow[rowSums(low)==0] <- k+1L
 effective <- pmin(len,firstLow-1L)
 err <- 10^(-q/10);err[is.na(err)] <- 0
 cum <- err
 if(k>1) for(j in 2:k) cum[,j] <- cum[,j-1L]+err[,j]
 lookup <- function(l){z <- numeric(n); ok <- l>0;z[ok] <- cum[cbind(which(ok),l[ok])];z}
 E <- L <- matrix(0,n,length(grid)); valid <- matrix(FALSE,n,length(grid))
 for(j in seq_along(grid)){
   t <- grid[j]; l <- if(t==0) effective else rep(t,n)
   ok <- l>=MINLEN & l<=effective & l<firstN
   L[,j] <- ifelse(ok,l,0); E[,j] <- Inf
   if(any(ok)) E[ok,j] <- cum[cbind(which(ok),l[ok])]
   valid[,j] <- ok
 }
 list(E=E,L=L,V=valid,rawLen=len,rawEE=lookup(len),Q=q)
}
# Compact histograms rather than storing millions of reads.
histtab <- function(x,br){h<-hist(x,breaks=br,plot=FALSE,include.lowest=TRUE);data.frame(Bin=head(br,-1),Count=h$counts)}
process <- function(i,tax){
 pair <- read_pair(i); n <- length(pair$f)
 if(!n) return(list(i=i,n=0L))
 g <- GRID[[tax]]; f <- metrics(pair$f,g$F);r <- metrics(pair$r,g$R)
 # Joint parameter grid: efficient paired intersections using matrix multiplication.
 cf <- expand.grid(TruncF=g$F,EEF=EE); cr <- expand.grid(TruncR=g$R,EER=EE)
 pf <- f$E[,match(cf$TruncF,g$F),drop=FALSE] <= rep(cf$EEF,each=n)
 pr <- r$E[,match(cr$TruncR,g$R),drop=FALSE] <= rep(cr$EER,each=n)
 counts <- crossprod(pf*1,pr*1)
 lens <- crossprod(f$V*1,r$V*1)
 # Exact geometric capacity of surviving pairs for fixed reference candidate;
 # compute for the illustrative maxEE=2,2 slice only (includes variable lengths).
 geo <- array(0,c(length(g$F),length(g$R),length(AMP[[tax]]),length(OV)))
 for(j in seq_along(g$F)) for(k in seq_along(g$R)){
  ok <- f$E[,j]<=2 & r$E[,k]<=2
  capacity <- f$L[ok,j]+r$L[ok,k]
  for(a in seq_along(AMP[[tax]])) geo[j,k,a,] <- vapply(OV,function(o) sum(capacity>=AMP[[tax]][a]+o),numeric(1))
 }
 p <- PILOT[[tax]]; jf <- match(p[1],g$F);jr <- match(p[2],g$R)
 stopifnot(!is.na(jf),!is.na(jr))
 okL <- f$V[,jf]&r$V[,jr];okE <- f$E[,jf]<=p[3]&r$E[,jr]<=p[4]
 h <- do.call(rbind,lapply(c('F','R'),function(d){x <- if(d=='F') f else r;j <- if(d=='F') jf else jr
  do.call(rbind,lapply(c('Input','Truncation','Truncation + maxEE'),function(s){v <- switch(s,Input=x$rawEE,Truncation=x$E[okL,j],`Truncation + maxEE`=x$E[okE,j]);z <- histtab(pmin(v,10),seq(0,10,.1));z$Direction<-d;z$Stage<-s;z}))}))
 l <- do.call(rbind,lapply(c('F','R'),function(d){x<-if(d=='F') f else r;z<-as.data.frame(table(x$rawLen));names(z)<-c('Length','Count');z$Length<-as.integer(as.character(z$Length));z$Direction<-d;z}))
 list(i=i,n=n,counts=counts,lens=lens,geo=geo,h=h,l=l,ret=c(sum(okL),sum(okE)))
}
# Write figures and tables per marker. All percentages use sampled paired reads.
for(tax in names(GRID)){
 idx <- which(meta$Taxon==tax);if(!length(idx)) next
 cat('\nMarker:',tax,' PCR replicates:',length(idx),'\n')
 od <- file.path(OUT,tax);fig <- file.path(od,'Figure');tab <- file.path(od,'Output')
 dir.create(fig,recursive=TRUE,showWarnings=FALSE);dir.create(tab,recursive=TRUE,showWarnings=FALSE)
 saveplot <- function(p,n,w=10,h=7) ggsave(file.path(fig,paste0(n,'.pdf')),p+theme_bw(),width=w,height=h)
 write <- function(x,n) write.csv(x,file.path(tab,paste0(n,'.csv')),row.names=FALSE)
 # Linux PBIL fork workers; reduce cores if memory constrained.
 res <- parallel::mclapply(idx,process,tax=tax,mc.cores=min(CORES,length(idx)),mc.preschedule=FALSE)
 if(any(vapply(res,inherits,logical(1),'try-error'))) stop('Worker failed for ',tax)
 manifest <- meta[idx,];manifest$SampledPairs <- vapply(res,function(z) z$n,numeric(1));write(manifest,'Manifest')
 res <- Filter(function(z) z$n>0,res);if(!length(res)) next
 total <- sum(vapply(res,function(z) z$n,numeric(1)))
 g <- GRID[[tax]];p <- PILOT[[tax]]
 cf <- expand.grid(TruncF=g$F,EEF=EE);cr <- expand.grid(TruncR=g$R,EER=EE)
 grid <- cbind(cf[rep(seq_len(nrow(cf)),nrow(cr)),],cr[rep(seq_len(nrow(cr)),each=nrow(cf)),])
 grid$Retention <- 100*as.vector(Reduce('+',lapply(res,'[[','counts')))/total
 grid$MedianSample <- apply(do.call(rbind,lapply(res,function(z) 100*as.vector(z$counts)/z$n)),2,median)
 write(grid,'Joint_ParameterGrid')
 len <- expand.grid(TruncF=g$F,TruncR=g$R);len$Retention <- 100*as.vector(Reduce('+',lapply(res,'[[','lens')))/total;write(len,'TruncationOnly')
 heat <- function(d,x,y,fill,title) ggplot(d,aes(x=factor(.data[[x]]),y=factor(.data[[y]]),fill=.data[[fill]]))+geom_tile()+geom_text(aes(label=round(.data[[fill]],1)),size=2.5)+scale_fill_viridis_c(limits=c(0,100))+labs(x=x,y=y,fill='%',title=title,subtitle='0 = no fixed truncation')
 saveplot(heat(len,'TruncF','TruncR','Retention','Truncation only'),'01_Truncation')
 sl <- subset(grid,EEF==2 & EER==2);saveplot(heat(sl,'TruncF','TruncR','Retention','Truncation + maxEE 2/2'),'02_Truncation_MaxEE')
 es <- subset(grid,TruncF==p[1]&TruncR==p[2]);saveplot(heat(es,'EEF','EER','Retention',paste('maxEE at truncLen',p[1],p[2])),'03_MaxEE')
 geo <- expand.grid(TruncF=g$F,TruncR=g$R,Amplicon=AMP[[tax]],MinOverlap=OV)
 geo$Retention <- 100*as.vector(Reduce('+',lapply(res,'[[','geo')))/total;write(geo,'Theoretical_Overlap')
 saveplot(heat(subset(geo,MinOverlap==20),'TruncF','TruncR','Retention','Geometry + maxEE 2/2; overlap >=20')+facet_wrap(~Amplicon),'04_Overlap_Heatmap',15,6)
 saveplot(ggplot(subset(geo,TruncF==p[1]&TruncR==p[2]),aes(MinOverlap,Retention,colour=factor(Amplicon)))+geom_line()+geom_point()+labs(colour='Insert length',y='Potentially retained pairs (%)',title='Theoretical overlap sensitivity at maxEE 2/2'),'05_Overlap_Sensitivity')
 hh <- aggregate(Count~Bin+Direction+Stage,do.call(rbind,lapply(res,'[[','h')),sum);hh <- hh[order(hh$Bin),];hh$Percent <- ave(hh$Count,hh$Direction,hh$Stage,FUN=function(x) if(sum(x)) 100*x/sum(x) else x);hh$CDF <- ave(hh$Percent,hh$Direction,hh$Stage,FUN=cumsum);write(hh,'EE_Distribution')
 saveplot(ggplot(hh,aes(Bin+.1,Count,colour=Stage))+geom_line()+facet_wrap(~Direction,scales='free_y')+labs(x='EE (last bin includes >=10)',title='Expected errors'),'06_EE_Distribution')
 saveplot(ggplot(hh,aes(Bin+.1,CDF,colour=Stage))+geom_step()+facet_wrap(~Direction)+labs(x='EE threshold',y='Cumulative %',title='Expected errors CDF'),'07_EE_CDF')
 ll <- aggregate(Count~Length+Direction,do.call(rbind,lapply(res,'[[','l')),sum);write(ll,'Read_Length');saveplot(ggplot(ll,aes(Length,Count,colour=Direction))+geom_line()+facet_wrap(~Direction,scales='free_y'),'08_Read_Length')
 ret <- do.call(rbind,lapply(res,function(z) data.frame(ID=meta$ID[z$i],Input=z$n,Truncation=z$ret[1],Filtered=z$ret[2])));write(ret,'Retention_PerSample')
 rr <- rbind(data.frame(ID=ret$ID,Stage='Truncation',Percent=100*ret$Truncation/ret$Input),data.frame(ID=ret$ID,Stage='Truncation + maxEE',Percent=100*ret$Filtered/ret$Input));saveplot(ggplot(rr,aes(Stage,Percent))+geom_boxplot(outlier.shape=NA)+geom_jitter(width=.15,alpha=.4),'09_Retention_PerSample')
 glob <- data.frame(Stage=factor(c('Input','Truncation','Filtered'),levels=c('Input','Truncation','Filtered')),Pairs=colSums(ret[,c('Input','Truncation','Filtered')]));glob$Percent <- 100*glob$Pairs/total;write(glob,'Retention_Global');saveplot(ggplot(glob,aes(Stage,Percent))+geom_col()+geom_text(aes(label=round(Percent,1)),vjust=-.4)+ylim(0,110),'10_Retention_Global')
 # DADA2 quality profiles for up to six nonempty PCR replicates.
 ii <- vapply(res,function(z) z$i,integer(1));ii <- head(ii,6)
 saveplot(plotQualityProfile(meta$F[ii]),'11_Quality_Forward',12,8);saveplot(plotQualityProfile(meta$R[ii]),'12_Quality_Reverse',12,8)
 if(RUN_PILOT){
  # Pilot uses complete files for a subset of PCR replicates; no chimera removal.
  ii <- vapply(res,function(z) z$i,integer(1));ii <- head(ii[order(manifest$SampledPairs[match(ii,idx)],decreasing=TRUE)],24)
  pd <- file.path(od,'Pilot',paste(p,collapse='_'));dir.create(pd,recursive=TRUE,showWarnings=FALSE)
  ff <- file.path(pd,paste0(meta$ID[ii],'_F.fastq.gz'));fr <- file.path(pd,paste0(meta$ID[ii],'_R.fastq.gz'))
  ft <- filterAndTrim(meta$F[ii],ff,meta$R[ii],fr,truncLen=p[1:2],maxEE=p[3:4],truncQ=TRUNCQ,minLen=MINLEN,maxN=0,rm.phix=TRUE,compress=TRUE,multithread=CORES)
  keep <- ft[,2]>0; if(!any(keep)) {warning('No pilot reads for ',tax);next}
  ff<-ff[keep];fr<-fr[keep]; ii<-ii[keep];ft<-ft[keep,,drop=FALSE]
  ef<-learnErrors(ff,multithread=CORES);er<-learnErrors(fr,multithread=CORES)
  saveplot(plotErrors(ef,nominalQ=TRUE),'Pilot_Error_F');saveplot(plotErrors(er,nominalQ=TRUE),'Pilot_Error_R')
  df<-lapply(ff,derepFastq);dr<-lapply(fr,derepFastq);af<-dada(df,err=ef,multithread=CORES);ar<-dada(dr,err=er,multithread=CORES)
  out<-list();lengths<-list()
  for(o in OV){for(j in seq_along(ii)){
   m<-mergePairs(af[[j]],df[[j]],ar[[j]],dr[[j]],minOverlap=o,maxMismatch=0,returnRejects=TRUE)
   accepted<-m[m$accept,,drop=FALSE];out[[length(out)+1L]]<-data.frame(ID=meta$ID[ii[j]],MinOverlap=o,Input=ft[j,1],Filtered=ft[j,2],Merged=sum(accepted$abundance))
   if(nrow(accepted)) lengths[[length(lengths)+1L]]<-data.frame(MinOverlap=o,Length=nchar(accepted$sequence),Abundance=accepted$abundance)
  }}
  z<-do.call(rbind,out);write(z,'Pilot_Merge_PerSample');z<-aggregate(cbind(Input,Filtered,Merged)~MinOverlap,z,sum);z$Retention<-100*z$Merged/z$Input;z$MergeRate<-100*z$Merged/z$Filtered;write(z,'Pilot_Merge_Global');saveplot(ggplot(z,aes(MinOverlap,MergeRate))+geom_line()+geom_point()+ylim(0,100),'13_Actual_Merge')
  if(length(lengths)){ll<-aggregate(Abundance~MinOverlap+Length,do.call(rbind,lengths),sum);write(ll,'Pilot_Amplicon_Length');saveplot(ggplot(ll,aes(Length,Abundance))+geom_col()+facet_wrap(~MinOverlap,scales='free_y'),'14_Actual_Amplicon_Length')}
 }
 cat('Done:',tax,' sampled pairs:',total,'\n')
}
