# OpenSWATH
We ran [OpenMS (v2.6.0)](https://hub.docker.com/layers/openms/executables/latest/images/sha256-84191d62898dc940ccfb208d5e64329f540cb84a84eea89ee4de02833f2d76b4?context=explore) in a similar way as used in the [original paper](https://doi.org/10.1038/s41467-017-00249-5). Since [pan-human library](https://doi.org/10.1038/sdata.2014.31) was used, extraction window was set to 900s.
```
OpenSwathWorkflow -in filename.mzML.gz -tr lib.pqp -tr_irt iRT.TraML -sort_swath_maps \
                  -out_osw filename.osw -out_chrom filename.chrom.mzML \
                  -threads 16 \
                  -readOptions cacheWorkingInMemory -tempDirectory /tmp \
                  -min_upper_edge_dist 1 \
                  -mz_extraction_window 75 -mz_extraction_window_unit ppm -mz_extraction_window_ms1 35 -mz_extraction_window_ms1_unit ppm \
                  -Scoring:DIAScoring:dia_extraction_window 75 -Scoring:DIAScoring:dia_extraction_unit ppm \
                  -rt_extraction_window 900 -extra_rt_extraction_window 100 \
                  -enable_ms1 true -Scoring:Scores:use_ms1_mi true \
                  -Scoring:Scores:use_mi_score true -Scoring:TransitionGroupPicker:compute_total_mi -Scoring:Scores:use_total_mi_score
```
The chromatograms were converted to sqMass format using    
`OpenSwathMzMLFileCacher -in filename.chrom.mzML -out filename.chrom.sqMass -lossy_compression false -threads 8`

# pyProphet
Next, we scored the features using [pyprophet (v2.1.0)](https://hub.docker.com/layers/pyprophet/pyprophet/pyprophet/2.1.10/images/sha256-a6b6bfe767b039321a93212782cf787f3c151a4910bee029af98185e03a60ef5?context=explore). Since merging scores of 229 runs is memory-intensive, we will [scale-up](http://openswath.org/en/latest/docs/pyprophet.html#scaling-up) the analysis by first subsample each run, and merge them. The merged run will be used to train the model for feature scoring.
```
# First subsample features from each run
for file in osw/*.osw ; do pyprophet subsample --in=$file --out=${file}s --subsample_ratio=0.005; done
pyprophet merge --template=lib.pqp --out=model.osw osw/*.osws
pyprophet score --in=model.osw --level=ms1ms2 --classifier=LDA --ss_initial_fdr=0.15 --ss_iteration_fdr=0.05 --pi0_lambda 0.4 0 0.
for file in osw/*.osw
do 
  pyprophet score --in=$file --apply_weights=model.osw --level=ms1ms2 --classifier=LDA --ss_initial_fdr=0.15 --ss_iteration_fdr=0.05 --pi0_lambda 0.4 0 0.
done

for file in osw/*.osw ; do pyprophet reduce --in=$file --out=${file}r; done
pyprophet merge --template=model.osw --out=model_global.osw osw/*.oswr
pyprophet peptide --context=experiment-wide --pi0_lambda 0.1 0.5 0.05 --in=model_global.osw
pyprophet peptide --context=run-specific --pi0_lambda 0.1 0.5 0.05 --in=model_global.osw
pyprophet peptide --context=global --pi0_lambda 0.1 0.5 0.05 --in=model_global.osw
pyprophet protein --context=experiment-wide --pi0_lambda 0.1 0.5 0.05 --in=model_global.osw
pyprophet protein --context=run-specific --pi0_lambda 0.1 0.5 0.05 --in=model_global.osw
pyprophet protein --context=global --pi0_lambda 0.1 0.5 0.05 --in=model_global.osw
```

The pyProphet thus provides two files: `model.osw` and `model_global.osw`, with feature scores and peptide+protein scores, respectively.
We can export the peaks for each run here if alignment is not needed.
```
for file in osw/*.osw
do
  pyprophet export --in=$file --out=$file'.tsv' --format=legacy_merged --max_rs_peakgroup_qvalue 1.0 --max_global_peptide_qvalue 0.01 --max_global_protein_qvalue 0.01
done
```

# TRIC
[TRIC](https://doi.org/10.1038/nmeth.3954) is the current state-of-the-art method for retention time alignment. It uses global alignment approach to establish peak-mapping. We used [TRIC v0.11.0](https://hub.docker.com/r/shubham1637/msproteomicstools/tags) in this analysis. A detailed tutorial is available [here](http://openswath.org/en/latest/docs/tric.html).

```
feature_alignment.py --in *.tsv --out feature_alignment05.tsv --out_matrix feature_matrix05.tsv
 --alignment_score 0.001 --method LocalMST --realign_method lowess_cython 
 --max_rt_diff 30 --mst:useRTCorrection True --mst:Stdev_multiplier 4.0 
 --max_fdr_quality 0.05 --target_fdr=0.01 --readmethod cminimal
```

# DIAlignR
Similar to the [Streptococcus data](https://github.com/shubham1637/DIAlignR/wiki/Streptococcus-Pyogenes-cell-lysate-analysis#dialignr), we performed alignment using three multirun methods. However, we divided the computation across multiple nodes to speed-up the alignment. We will only align peptides which are necessary, here defined as identified at 1% global FDR. This would reduce number of alignments and save computation time.   

### Get peptides to be aligned
```
# First get peptides at 1% FDR
con <- DBI::dbConnect(RSQLite::SQLite(), "model_global.osw")
query <- "SELECT PEPTIDE_ID, MODIFIED_SEQUENCE, QVALUE FROM SCORE_PEPTIDE
 INNER JOIN PEPTIDE ON PEPTIDE.ID = SCORE_PEPTIDE.PEPTIDE_ID
 WHERE SCORE_PEPTIDE.CONTEXT = 'global' AND SCORE_PEPTIDE.QVALUE<=0.01 AND PEPTIDE.DECOY=0"
peps <- DBI::dbGetQuery(con,query)
peps <- peps[order(peps$PEPTIDE_ID),]
write.table(peps, "Peptides1FDR.tsv", row.names = F, quote=F, sep = '\t')
```

### Step 0: Parameters
Since, each node have separate R environment, you need to copy the relevant files to each node and execute the code below.
```
library(DIAlignR)
library(BiocParallel)
fractions <- 10
params <- paramsDIAlignR()
params[["transitionIntensity"]] <- TRUE
params[["hardConstrain"]] <- TRUE
params[["globalAlignmentFdr"]] <- 0.0001
params[["polyOrd"]] <- 3L
params[["RSEdistFactor"]] <- 4.0
params[["fractionNum"]] <- fractions
params[["batchSize"]] <- 1000L
params[["context"]] <- "experiment-wide"

oswMerged <- FALSE
scoreFile <- 'model_global.osw'
x <- read.table("Peptides1FDR.tsv", sep="\t", header=TRUE)
peps <- x$ID
dataPath <- "."
```

## Star alignment
Execute the code below once. This step reads osw files and store features in a RData object.
```
### EXECUTE STEP0 CODE
outFile <- "AllSiteStar"
BiocParallel::register(BiocParallel::MulticoreParam(workers = 4, progressbar = TRUE))
DIAlignR::script1(dataPath, outFile, params, oswMerged, applyFun = BiocParallel::bplapply)}
```

Copy the files on each computing node, and execute following code. Provide the fraction number you want to align. 
```
### EXECUTE STEP0 CODE
outFile <- "AllSiteStar"
fraction <- 7 # 1:fractionNum
params[["fraction"]] <- fraction
DIAlignR::script2(dataPath, outFile, params, oswMerged, scoreFile=scoreFile, peps=peps)
```

## MST alignment
Execute the code below. This step calculates the MST, reads osw files, and store features in a RData object.
```
### EXECUTE STEP0 CODE
outFile <- "AllSiteMst"
BiocParallel::register(BiocParallel::MulticoreParam(workers = 4, progressbar = TRUE))
mstScript1(dataPath, outFile, params, oswMerged, applyFun = BiocParallel::bplapply)
```

Copy the files on each computing node, and execute following code. Provide the fraction number you want to align. 
```
### EXECUTE STEP0 CODE
outFile <- "AllSiteMst"
fraction <- 7 # 1:fractionNum
params[["fraction"]] <- fraction
mstNet <- "PRINTED I\n PREVIOUS STEP"
DIAlignR::script2(dataPath, outFile, params, oswMerged, scoreFile, peps, mstNet, applyFun = lapply)
```

## Progressive alignment
We divide the calculation here in 18 nodes. In general, it cuts the hierarchical tree into 18 branches and alignment is performed on each branch independently, that are later combined.   
  At first, we calculate the tree and store the features and other relevant structures in a `RData` object. The tree will be printed-out on screen.   

### Step1 Calculate hierarchical tree
```
### EXECUTE STEP0 CODE
params[["fractionNum"]] <- 18L
params[["batchSize"]] <- 10000L
outFile <- "AllSiteProg"

BiocParallel::register(BiocParallel::MulticoreParam(workers = 4, progressbar = TRUE))
progTree1(dataPath, outFile, params, oswMerged=oswMerged, scoreFile=scoreFile, peps=peps, applyFun = BiocParallel::bplapply)
warnings()
```

### Step2 Perform alignment for each branch
Copy the relevent files on each node. Execute the code below for each fraction.
```
### EXECUTE STEP0 CODE
params[["fractionNum"]] <- 18L
params[["batchSize"]] <- 10000L
fraction <- 7 # 1:fractionNum
params[["fraction"]] <- fraction 
progSplit2(dataPath, params, outFile, oswMerged, applyFun=lapply)
warnings()
```

### Step3 Combine all branches
This step combines all branches and creates a root node. Subsequenly, alignment is propagated from root to all 18 branches.
```
### EXECUTE STEP0 CODE
params[["fractionNum"]] <- 18L
params[["batchSize"]] <- 10000L
progComb3(dataPath, params, outFile, oswMerged, applyFun=lapply)
warnings()
```

### Step4 Propagate alignment to leaves
Propagate peak mappings to all runs. Execute the code below to separately for each computing node.
```
params[["fractionNum"]] <- 18L
params[["batchSize"]] <- 10000L
fraction <- 7 # 1:fractionNum
params[["fraction"]] <- fraction 
progSplit4(dataPath, params, outFile, oswMerged, applyFun=lapply)
warnings()
```

## Analyze DIAlignR output
The tsv files produced by DIAlignR can be combined with bash:
```
head -n 1 AllSite_1_10.tsv > AllSite.tsv
for file in AllSite_*_10.tsv; do tail -n +2 $file; done >> AllSite.tsv
```

```
library(data.table)
library(dplyr)
filename <- "model.osw"
getTransitions <- function(filename){
  con <- DBI::dbConnect(RSQLite::SQLite(), dbname = filename)
  peps <- DBI::dbReadTable(con, "PRECURSOR_PEPTIDE_MAPPING")
  transitions <- DBI::dbReadTable(con, "TRANSITION_PRECURSOR_MAPPING")
  DBI::dbDisconnect(con); rm(con)
  transitions <- dplyr::rename(transitions, aggr_Fragment_Annotation = TRANSITION_ID, precursor = PRECURSOR_ID) %>%
    dplyr::group_by(precursor) %>%
    dplyr::summarise(aggr_Fragment_Annotation = list(aggr_Fragment_Annotation))
  transitions <- as.data.table(transitions)
  transitions
}

getProteins <- function(filename, file2){
  con <- DBI::dbConnect(RSQLite::SQLite(), dbname = filename)
  proteins <- DBI::dbGetQuery(con,
           "SELECT PEPTIDE_ID As Peptide, PROTEIN_ACCESSION As ProteinName
           FROM PEPTIDE_PROTEIN_MAPPING
           INNER JOIN PROTEIN ON PROTEIN.ID = PEPTIDE_PROTEIN_MAPPING.PROTEIN_ID
           WHERE PROTEIN.DECOY = 0
           ")
  DBI::dbDisconnect(con); rm(con)
  proteins <- proteins[grep("1/", proteins$Protein),]
  peps <- read.table(file2, header = TRUE, sep=' ')
  proteins <- proteins[proteins$Peptide %in% peps$ID,]
  proteins
}

df <- fread("AllSite.tsv", sep = '\t', header = TRUE)
transitions <- getTransitions(filename)
proteins <- getProteins(filename, peps)
df <- merge(df, transitions, by = "precursor")
df <- merge(df, proteins, by = "Peptide")
```

Filter the file based on mscore and use signal integration derived peaks as described [here](https://github.com/shubham1637/DIAlignR/wiki/Streptococcus-Pyogenes-cell-lysate-analysis#progressive-alignment).