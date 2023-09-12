Following script is executed for data analysis.

```
library(data.table)
library(dplyr)
library(ggplot2)
library(ggrepel)
source("src/functions.R")
library(RColorBrewer)
library(nlme)
library(lme4)

###########################################################
df1 <- readRDS("pyDF.rds")
globalPep <- read.table("Peptides10FDR.tsv", header = T, sep='\t')
df1 <- df1[peptide %in% globalPep$PEPTIDE_ID[globalPep$QVALUE <= 0.01],]
#globalProtein <- read.table("Protein10FDR.tsv", header = T, sep='\t')
#df1 <- df1[protein %in% globalProtein$PROTEIN_ACCESSION[globalProtein$QVALUE <= 0.1],]
df1[mscore <= 0.01,.N] # 16697787
df1 <- df1[intensity > 0 & mscore <= 0.01,]
# saveRDS(df1, "dfU.rds")

# qdf <- unique(precQuery())
# write.table(qdf, "qdf.tsv", row.names=F, sep='\t', quote=F)

df2 <- fread("mst/AllBatch05.tsv", header= T, sep = '\t')
globalPep <- read.table("Peptides10FDR.tsv", header = T, sep='\t')
df2 <- df2[peptide_id %in% globalPep$PEPTIDE_ID[globalPep$QVALUE <= 0.01],]
df2[, m_score:=ifelse(is.na(m_score)&any(!is.na(m_score)),
          min(m_score,na.rm=T), m_score),by=.(peptide_id, run)]
df2[, m_score:=ifelse(any(is.na(m_score)),
                      m_score,min(m_score)),by=.(peptide_id, run)]
# df2 <- df2[alignment_rank == 1L & m_score <= 0.025,]
qdf <- read.table("qdf.tsv", header=TRUE, sep='\t')
df2 <- merge(df2, qdf)
df2 <- df2[alignment_rank == 1L & (m_score <= 0.025 | (is.na(m_score) & qvalue<=0.025)),]
df2 <- df2[,.(peptide_id,precursor,run,intensity)]

transitions <- read.table("transitions.tsv", header=T, sep='\t')
transitions <- as.data.table(transitions)
transitions <- transitions[order(precursor, transitionID),]
transitions <- transitions[,.(transitionID = list(transitionID)), by = precursor]
df2 <- merge(df2, transitions, by = "precursor")
df2$intensity <- lapply(df2$intensity, function(x) as.numeric(strsplit(x, ",")[[1]]))
df2 <- df2[, lapply(.SD, unlist), by = .(peptide_id, precursor, run)]
df2 <- df2[intensity > 0,]
colnames(df2)[colnames(df2) == "peptide_id"] <- "peptide"
colnames(df2)[colnames(df2) == "protein_id"] <- "protein"
colnames(df2)[colnames(df2) == "transitionID"] <- "transition"
# saveRDS(df2, "dfA_05.rds") df2 <- readRDS("dfA_05.rds")
df2[,.N] # 19485887 20538379

################################################################
library(data.table)
library(ggplot2)
library(dplyr)

df1 <- readRDS("dfU.rds")
bInfo <- read.table("doc/BatchInfo.tsv", sep= '\t', header=TRUE)
sInfo <- read.table("doc/VisitSampleMap.tsv", sep= '\t', header=TRUE)

nAll <- df1[,uniqueN(transition)] # 46351
x <- df1[,.N,by =(run)]
rmvRN <- x$run[x$N < mean(x$N) - 1.96*sd(x$N)] #4950
# rmvRN <- x$run[x$N < 6000]
rmvRN <- c(rmvRN, "022817_V4_Plasma_8ug_E1001-4022-02-3-V3-Plasma005",
           "031217_V5_Plasma_8ug_D11_001-7030-V5-Plasma084",
           "022817_V4_Plasma_8ug_F8_026-4011-V3-Plasma062")
x <- merge(x,bInfo, by.x = "run", by.y = "Filename")
batches <- c("V2","V3","V4","V1","V5","V7","M2","V6","V8","M3","V10","V9")
x$Batch <- factor(x$Batch, levels=batches)
ggplot(x, aes(x= Batch, y = N, col=column)) + geom_boxplot() + theme_bw()

dfTotal <- df1[,.(total = sum(intensity)),by=run]
x <- merge(dfTotal,bInfo[, c("Filename","order","Batch")], by.x = "run", by.y = "Filename")
x$Batch <- factor(x$Batch, levels=batches)
ggplot(x, aes(x=order, y=log2(total), col=Batch)) +
  geom_point(size = 0.3)+geom_smooth(method="lm", se=T) +
  coord_cartesian(ylim = c(26,33)) + theme_bw()
df1 <- df1[!(run %in% rmvRN),]
medi <- getMedianT(df1)
df1[,uniqueN(run)] # 925
# write.table(medi, file = "medianTransitions_925.tsv", sep='\t', quote=FALSE, row.names = F)


##############################################################
dfA <- readRDS("dfA_025.rds")
proteins <- getProteins()
dfA <- merge(dfA, proteins,by = "peptide", all.x = TRUE)
dfA <- dfA[!(run %in% rmvRN),]
colnames(dfA)[colnames(dfA) == "peptide_id"] <- "peptide"
colnames(dfA)[colnames(dfA) == "protein_id"] <- "protein"
colnames(dfA)[colnames(dfA) == "transitionID"] <- "transition"
medi2 <- getMedianT(dfA)
# write.table(medi2, file = "medianTransitions2_925.tsv", sep='\t', quote=FALSE, row.names = F)

###########################################################
k <- df1[, .(N = uniqueN(run)), by=precursor]
nrun <- length(unique(df1$run))
comps <- c(0.0, 0.2,0.4,0.6,0.8,1.0)
keep <- lapply(comps, function(comp) k[N >= nrun*comp, precursor])
# saveRDS(keep, "store/precU.rds")

####### top 5 transitions ##################################################
dfU <- readRDS("dfU.rds")
dfU <- getMedianized(dfU,"medianTransitions2_925.tsv")
dfA <- readRDS("dfA_025.rds")
proteins <- getProteins()
dfA <- merge(dfA, proteins,by = "peptide", all.x = TRUE)
dfA <- getMedianized(dfA,"medianTransitions2_925.tsv")

if(FALSE){
  # Select top5 transitions
  keep <- readRDS("store/precA_025.rds") # Change with precA
  for(i in 1:6){
    keepPrec <- keep[[i]]
    df <- data.table(dfA)
    # df2 <- unique(df[,.(peptide, transition)])
    # df2 <- group_by(df2, peptide) %>% summarise(n = n()) %>% arrange(n)
    # tran3Pep <- df2$peptide[df2$n<=3]
    # df <- df[!peptide %in% tran3Pep,]
    df <- df[precursor %in% keepPrec,]
    filename <- paste0("store/transitionA25_", letters[i],".txt")
    trans <- top_N_Trans(df, 5L)
    write(trans, filename)
  }
  for(i in 1:6){
    keepPrec <- keep[[i]]
    df <- data.table(dfA)
    df <- df[precursor %in% keepPrec,]
    filename <- paste0("store/transitionA25_", letters[i],".txt")
    trans <- scan(filename, integer())
    df <- df[df$transition %in% trans,]
    peps <- top_N_Pep(df, 3L)
    filename <- paste0("store/peptideA25_", letters[i],".txt")
    write(peps, filename)
  }
}

x <- sCorr1(dfU)
summary(c(x))
cols = colorRampPalette(brewer.pal(11, "RdBu"))(100)
image(t(x), col = cols, zlim = c(-1,1))

dfA <- readRDS("dfA_025.rds")
proteins <- getProteins()
dfA <- merge(dfA, proteins,by = "peptide", all.x = TRUE)
medi <- read.table("medianTransitions_925.tsv", header = T, sep = '\t')
dfA <- merge(dfA, medi, by = "run")
dfA$intensity <- dfA$intensity/dfA$median
dfA$median <- NULL

x <- sCorr1(dfA)
summary(c(x))
cols = colorRampPalette(brewer.pal(11, "RdBu"))(100)
image(t(x), col = cols, zlim = c(-1,1))

####### Peptide level analysis ##################################################
dfU <- readRDS("dfU.rds")
medi <- read.table("medianTransitions_925.tsv", header = T, sep = '\t')
trans <- scan("store/transitionU_c.txt", integer())
peps <- scan("store/peptideU_c.txt", integer())
df <- dfe(dfU,medi,trans,peps)
nrow(df)*100/(df[,uniqueN(run)]*df[,uniqueN(peptide)]) # 76%
df[,uniqueN(protein),by = run][,sum(V1)]/(df[,uniqueN(run)]*df[,uniqueN(protein)]) # 84%
df[,uniqueN(protein)] # 215 proteins
x <- sCorr2(df)
summary(c(x))
cols = colorRampPalette(brewer.pal(11, "RdBu"))(100)
image(t(x), col = cols, zlim = c(-1,1))


dfA <- readRDS("dfA_025.rds")
proteins <- getProteins()
dfA <- merge(dfA, proteins,by = "peptide", all.x = TRUE)
medi <- read.table("medianTransitions_925.tsv", header = T, sep = '\t')
trans <- scan("store/transitionA25_c.txt", integer())
peps <- scan("store/peptideA25_c.txt", integer())
df <- dfe(dfA,medi,trans,peps)
nrow(df)*100/(df[,uniqueN(run)]*df[,uniqueN(peptide)]) # 76%
df[,uniqueN(protein),by = run][,sum(V1)]/(df[,uniqueN(run)]*df[,uniqueN(protein)]) # 84%
df[,uniqueN(protein)] # 215 proteins
x <- sCorr2(df)
summary(c(x))
cols = colorRampPalette(brewer.pal(11, "RdBu"))(100)
image(t(x), col = cols, zlim = c(-1,1))

for(i in 1: nrow(d)){
  d[i, ] <- d[i,]/sd(d[i,], na.rm = T)
}

####### Include batch effects in the model ##################################################
df <- getdfA_025()
bInfo <- read.table("doc/BatchInfo.tsv", sep= '\t', header=TRUE)
pr <- getBatchGene(df, bInfo)
colnames(pr)[2:3] <- c("pvalue", "effect")
pr <- pr[!is.na(pr$pvalue) & !is.na(pr$effect),]
pr$p.adj <- p.adjust(pr$pvalue, "BH")
pr$sig <- ifelse(((pr$p.adj <= 0.05) & (abs(pr$effect) >= 0.4)), TRUE, FALSE)
sum(pr$sig)

####### Include only healthy samples ##################################################
bInfo <- read.table("doc/BatchInfo.tsv", sep= '\t', header=TRUE)
bInfo <- bInfo[bInfo$Health_Status %in% c("Healthy","0"),]
unique(proteins$accession[proteins$protein %in% pr$protein[pr$sig]])
pr$protein[pr$sig]

######## Volcano plot (IR v/s IS) ##########################################
source("src/functions.R")
bInfo <- getBatchInfo()
#bInfo <- bInfo[which(bInfo$Days == 0),]
bInfo <- bInfo[bInfo$Health_Status %in% c("Healthy","0"),]
proteins <- getProteins()
# write(unique(proteins$accession), "background.txt")
uniprot <- read.table("Uniprot.tsv", header = T, sep ='\t')

dfU <- readRDS("dfU.rds")
rmv <- unique(dfU[,.(peptide, transition)])[,.N, by = peptide][N<=3,][["peptide"]]
medi <- read.table("medianTransitions_925_c.tsv", header = T, sep = '\t')
trans <- scan("store/transitionU_c.txt", integer())
peps <- scan("store/peptideU_c.txt", integer())
df <- dfe(dfU,medi,trans,peps)
df <- df[!peptide %in% rmv,]
pr <- getBatchGene(df, bInfo, F)
colnames(pr)[2:3] <- c("pvalue", "effect")
pr <- pr[!is.na(pr$pvalue) & !is.na(pr$effect),]
pr$p.adj <- p.adjust(pr$pvalue, "BH")
pr$sig <- ifelse(((pr$p.adj <= 0.05) & (abs(pr$effect) >= log2(1.25))), TRUE, FALSE)
uniprot[uniprot$UNIPROTKB %in% pr$protein[pr$sig],"GENES"]
pr1 <- pr
pr1$Gene <- uniprot$GENECARDS[match(pr1$protein, uniprot$UNIPROTKB)]
# saveRDS(pr1, "pr1.rds")
# volcanoPlot(pr1) # 430 370

df <- getdfA_025()
pr <- getBatchGene(df, bInfo, F)
colnames(pr)[2:3] <- c("pvalue", "effect")
pr <- pr[!is.na(pr$pvalue) & !is.na(pr$effect),]
pr$p.adj <- p.adjust(pr$pvalue, "BH")
pr <- merge(pr, unique(proteins[,c("protein","accession")]), by = "protein")
pr$sig <- ifelse(((pr$p.adj <= 0.05) & (abs(pr$effect) >= log2(1.25))), TRUE, FALSE)
uniprot[uniprot$UNIPROTKB %in% pr$accession[pr$sig],"GENES"]
pr2 <- pr
pr2$Gene <- uniprot$GENECARDS[match(pr2$accession, uniprot$UNIPROTKB)]
# saveRDS(pr2, "pr2.rds")
# pr2 <- readRDS("pr2.rds")
volcanoPlot(pr2) # 430 370
pr2$ff <- "plain"
pr2$ff[pr2$Gene %in% c('HPR','IGKC','HP','IGHG2','IGHV3-23')] <- "bold"
volcanoPlot333(pr2) # 430 370
# genes <- c('ADIPOQ','CNDP1','LPA','APOD','HPR','IGHD','IGLV6-57','IGKC','HP','IGHG2','PZP')
# 430 370
genes <- union(pr2$Gene[pr2$sig],pr1$Gene[pr1$sig])
arrow1 <- pr1[pr1$Gene %in% genes,c("pvalue","effect","Gene")]
arrow2 <- pr2[pr2$Gene %in% genes,c("pvalue","effect","Gene")]
arrow1 <- arrow1[match(genes, arrow1$Gene),]
arrow2 <- arrow2[match(genes, arrow2$Gene),]
arrow1$group <- 1:nrow(arrow1)
arrow2$group <- 1:nrow(arrow2)
arrowData <- rbind(arrow1, arrow2)
pr2$sig <- ifelse(pr2$sig, "b", "a")
temp <- pr1[pr1$Gene %in% genes,]
temp$sig <- "c"
colnames(temp)[colnames(temp) == "protein"] <- "accession"
temp$ff <- "plain"
cols <- c('pvalue','effect','p.adj','accession','sig','Gene','ff')
pr <- rbind(pr2[,cols], temp[,cols])
volcanoPlot444(pr, arrowData)
# 430 370

df1 <- readRDS("df1.rds")
df2 <- readRDS("df2.rds")
x1 <- data.frame(table(df1$Gene))
x2 <- data.frame(table(df2$Gene))
colnames(x1) <- c("Gene", "count1")
colnames(x2) <- c("Gene", "count2")
df <- merge(x1, x2)
df$diff <- df$count2 - df$count1
temp <- merge(df1,df2, by = c("run", "peptide","Gene","Condition"),all = T)
temp$diff <- temp$intensity.x / temp$intensity.y
temp <- temp[is.na(temp$diff) | abs(temp$diff -1 ) > 0.001,]
temp <- dplyr::group_by(temp, Gene) %>%
  dplyr::summarise(added=sum(is.na(intensity.x)),
                   removed=sum(is.na(intensity.y)),
                   changed=sum(!is.na(diff))) %>% data.frame()
df <- merge(df, temp)
df$diff <- df$diff/df$count1
df$added <- df$added/df$count1
df$removed <- df$removed/df$count1
df$changed <- df$changed/df$count1
x1 <- tidyr::pivot_longer(df, c("changed","removed","added"),names_to="action")
notkeep <- c('CNDP1', 'IGHD', 'PZP')
ggplot(x1, aes(x=as.factor(Gene), y=value, fill = action)) +
  geom_col(position = position_dodge2(preserve = "single", padding = 0)) +
  theme_bw() + xlab("Gene") + ylab("Events") +
  theme(panel.grid.minor.y = element_blank(),
        panel.grid.major.x = element_blank(),
        legend.position = "bottom",
        plot.title = element_text(hjust = 0.5, size = 10)) +
  geom_vline(xintercept=seq(1.5, 11-0.5, 1), lwd=0.2, colour="gray")
# 570 270

df <- data.frame(FDR = c('a',rep('b',3), rep('c',3)),
                 align = c(0, c(1,2,3),c(1,2,3)),
                 N = c(7,5,10,10,5,7,9))
df$FDR <- as.factor(df$FDR)
df$align <- as.factor(df$align)
ggplot(df, aes(x = FDR, y = N, fill=align)) +
  geom_col(position = position_dodge2(preserve = "single", padding = 0)) +
  scale_fill_discrete('align') + xlab("FDR") + ylab("# Sig protein") +
  theme_bw() + theme(legend.position="bottom")

######## Longitudinal analysis for infection ##########################################
source("src/functions.R")
proteins <- getProteins()
uniprot <- read.table("Uniprot.tsv", header = T, sep ='\t')
df <- getdfA_025()
bInfo <- batchEvents()
pr <- getLongGene(df, bInfo)
colnames(pr)[2:3] <- c("pvalue", "effect")
pr <- pr[!is.na(pr$pvalue) & !is.na(pr$effect),]
pr$p.adj <- p.adjust(pr$pvalue, "BH")
pr <- merge(pr, unique(proteins[,c("protein","accession")]), by = "protein")
pr$Gene <- uniprot$GENECARDS[match(pr$accession, uniprot$UNIPROTKB)]
pr$sig <- ifelse(((pr$p.adj <= 0.05)), TRUE, FALSE)
# saveRDS(pr, "RVI.rds")
pr$ff <- "plain"
pr$ff[pr$Gene %in% c('SERPINA5','IL1RAP','CPN2','LUM','CPB2','APOC3','C9')] <- "bold"
volcanoPlot2(pr) # 420 370
sum(pr$p.adj <= 0.05)
uniprot[uniprot$UNIPROTKB %in% pr$accession[pr$p.adj <= 0.05],"GENES"]

source("src/functions.R")
dfU <- readRDS("dfU.rds")
rmv <- unique(dfU[,.(peptide, transition)])[,.N, by = peptide][N<=3,][["peptide"]]
medi <- read.table("medianTransitions_925_c.tsv", header = T, sep = '\t')
trans <- scan("store/transitionU_c.txt", integer())
peps <- scan("store/peptideU_c.txt", integer())
df <- dfe(dfU,medi,trans,peps)
df <- df[!peptide %in% rmv,]
bInfo <- batchEvents()
pr <- getLongGene(df, bInfo)
colnames(pr)[2:3] <- c("pvalue", "effect")
pr <- pr[!is.na(pr$pvalue) & !is.na(pr$effect),]
pr$p.adj <- p.adjust(pr$pvalue, "BH")
sum(pr$p.adj <= 0.05)
uniprot[uniprot$UNIPROTKB %in% pr$protein[pr$p.adj <= 0.05],"GENES"]
pr$sig <- ifelse(((pr$p.adj <= 0.05)), TRUE, FALSE)
pr$Gene <- uniprot$GENECARDS[match(pr$protein, uniprot$UNIPROTKB)]
#pr$sig <- ifelse(((pr$p.adj <= 0.05) & (abs(pr$effect) >= log2(1.25))), TRUE, FALSE)
# saveRDS(pr, "RVI_U.rds")
# Infection_Early Infection_Middle Infection_Late Infection_Recovery_Early Infection_Recovery_Late
# Imz_Early Imz_Middle Imz_Late Imz_Recovery_Early Imz_Recovery_Late
# Ant_Early Ant_Middle Ant_Late Ant_Recovery_Early Ant_Recovery_Late

pr1 <- readRDS("RVI_U.rds")
pr2 <- readRDS("RVI.rds")
genes <- union(pr2$Gene[pr2$sig],pr1$Gene[pr1$sig])
arrow1 <- pr1[pr1$Gene %in% genes,c("pvalue","effect","Gene")]
arrow1 <- rbind(arrow1, data.frame(pvalue=NA, effect=NA, Gene = 'IL1RAP'))
arrow2 <- pr2[pr2$Gene %in% genes,c("pvalue","effect","Gene")]
arrow1 <- arrow1[match(genes, arrow1$Gene),]
arrow2 <- arrow2[match(genes, arrow2$Gene),]
arrow1$group <- 1:nrow(arrow1)
arrow2$group <- 1:nrow(arrow2)
arrowData <- rbind(arrow1, arrow2)
pr2$sig <- ifelse(pr2$sig, "b", "a")
temp <- pr1[pr1$Gene %in% genes,]
temp$sig <- "c"
colnames(temp)[colnames(temp) == "protein"] <- "accession"
temp$ff <- "plain"
cols <- c('pvalue','effect','p.adj','accession','sig','Gene','ff')
pr <- rbind(pr2[,cols], temp[,cols])
volcanoPlot2(pr) + geom_path(data = arrowData, aes(x = -effect, y = -log10(pvalue), group = group),
            size = 0.2,
            arrow=arrow(angle=20, type='closed', length = unit(0.05, "inches")))
# 420 370

volcanoPlot444(pr, arrowData) +

###### Fuzzy clustering analysis ###############
source("src/functions.R")
uniprot <- read.table("Uniprot.tsv", header = T, sep ='\t')
uniprot <- uniprot[!uniprot$GENECARDS %in% c("HBA2","LGALS7B"),]
if(T){
  df <- getdfA_025()
} else{
  dfU <- readRDS("dfU.rds")
  medi <- read.table("medianTransitions_925_c.tsv", header = T, sep = '\t')
  trans <- scan("store/transitionU_c.txt", integer())
  peps <- scan("store/peptideU_c.txt", integer())
  df <- dfe(dfU,medi,trans,peps)
}
bInfo <- batchEvents()
df1 <- filterDf3(df, bInfo)
cf <- plyr::ddply(df1, c("peptide"), batch3_nlme)
cf <- reshape2::melt(cf, id.vars= "peptide", value.name = "batchEffect")
cf$type <- "eff1"
cf$type[grep("Acq", cf$variable)] <- "eff2"
cf$variable <- sub(":AcqOrder", "", cf$variable)
cf$variable <- sub("Batch", "", cf$variable)
colnames(cf)[2] <- "Batch"
cf <- reshape2::dcast(cf, peptide+Batch~type, value.var = "batchEffect")
df1 <- merge(df1, cf, by = c("peptide", "Batch"))
df1 <- df1[!is.na(df1$eff1),]
df1$eff2[is.na(df1$eff2)] <- 0
df1$intensity <- df1$intensity - df1$eff1 - df1$eff2*df1$AcqOrder
# For each person, each event2, find baseline average for event1 
# subtract it from event1
baseline <- df1 %>% dplyr::filter(event1 == 1L) %>%
  group_by(Name, peptide, event2) %>%
  dplyr::summarise(m = mean(intensity))
df1 <- merge(df1, baseline, by = c("Name", "peptide", "event2"))
df1$intensity <- df1$intensity - df1$m
df <- df1 %>% dplyr::group_by(Name,protein,peptide,event2,event1) %>%
  dplyr::summarise(intensity = mean(intensity)) %>%
  dplyr::group_by(protein,peptide,event2,event1) %>%
  dplyr::summarise(intensity = mean(intensity)) %>%
  dplyr::group_by(protein,peptide,event1) %>%
  dplyr::summarise(intensity = mean(intensity)) %>%
  as.data.frame()

# saveRDS(df, "mFuzzDf.rds")
if(F){
  df <- df[df$protein != "iRT_protein",]
}
df <- reshape2::melt(df, id.vars = c("protein", "peptide"),
          value.name = "intensity", variable.name = "event1")
df <- df %>% dplyr::group_by(protein,event1) %>%
  dplyr::summarise(intensity = sum(intensity)) %>%
  as.data.frame()
# Plot for significant genes
df <- merge(df, unique(proteins[,c("protein","accession")]), by = "protein")
df <- df[df$accession != "iRT_protein",]
df <- df[df$protein != 1891,]
genesDown <- c('CPN2','CNDP1','SERPINA5','GPLD1',
           'CPB2','IL1RAP','LUM','APOA4','APOC3')
genesUp <- c('SAA1','LRG1','LBP','C9')
accs <- uniprot$UNIPROTKB[uniprot$GENECARDS %in% genesDown]
ggplot(dplyr::filter(df, accession %in% accs),
       aes(x= event1, y = intensity, group= c(peptide))) +
  geom_line() + theme_bw()

# Get the fuzzy clustering
library(factoextra)
library(NbClust)
library(Mfuzz)
df <- reshape2::dcast(df, protein+peptide~event1, value.var = "intensity")
# df <- readRDS("mFuzzDf.rds")
exprs <- as.matrix(df[,3:7])
SDs <- apply(exprs, MARGIN=1,sd)
plot(sort(SDs), type='l') # Can't figure out filtering threshold

x <- t(scale(t(exprs),center = TRUE,scale = TRUE))
fviz_nbclust(x, kmeans, method = "wss") +
  geom_vline(xintercept = 4, linetype = 2)+
  labs(subtitle = "Elbow method")
# cselection(fiberSet,2.13)
# It suggests 4 clusters

fiberSet <- ExpressionSet(assayData=exprs)
fiberSet <- standardise(fiberSet)
m1 <- mestimate(fiberSet) #fuzzifier = 2.13 / 2.137995
cl <- mfuzz(fiberSet, c=4, m=m1)
mfuzz.plot2(fiberSet, cl=cl, mfrow=c(2,2),
            xlab="Event",ylab="Protein changes",
            colo = 'fancy', time.labels=c('-H','IE','IL','IR','+H'))
mfuzzColorBar(col="fancy",main="Membership",cex.main=1)
acore.list <- acore(fiberSet,cl=cl,min.acore=0.6)
x <- merge(proteins,uniprot,by.x = "accession",by.y = "UNIPROTKB", all.x=T)
x <- x[x$accession != "iRT_protein",]
x$GENECARDS[match(df$peptide[as.integer(acore.list[[1]]$NAME)], x$peptide)]
```