# OpenSWATH

[OpenMS (v2.6.0)](https://hub.docker.com/layers/openms/executables/latest/images/sha256-84191d62898dc940ccfb208d5e64329f540cb84a84eea89ee4de02833f2d76b4?context=explore) is ran as following:

```
OpenSwathWorkflow -in filename.mzML.gz -tr lib.pqp -tr_irt iRT.TraML -sort_swath_maps \
                  -out_osw filename.osw -out_chrom filename.chrom.mzML \
                  -threads 8 \
                  -readOptions cacheWorkingInMemory -tempDirectory /tmp \
                  -min_upper_edge_dist 1 \
                  -mz_extraction_window 75 -mz_extraction_window_unit ppm -mz_extraction_window_ms1 35 -mz_extraction_window_ms1_unit ppm \
                  -Scoring:DIAScoring:dia_extraction_window 75 -Scoring:DIAScoring:dia_extraction_unit ppm \
                  -enable_ms1 true -Scoring:Scores:use_ms1_mi true \
                  -extra_rt_extraction_window 100 \
                  -mz_correction_function quadratic_regression_delta_ppm \
                  -Scoring:TransitionGroupPicker:background_subtraction exact \
                  -Scoring:TransitionGroupPicker:PeakIntegrator:baseline_type vertical_division_min \
                  -Scoring:Scores:use_mi_score true -Scoring:TransitionGroupPicker:compute_total_mi -Scoring:Scores:use_total_mi_score
```
The chromatograms were converted to sqMass format using    
`OpenSwathMzMLFileCacher -in filename.chrom.mzML -out filename.chrom.sqMass -lossy_compression false -threads 8`

# pyProphet
Next, we scored the features using [pyprophet (v2.1.0)](https://hub.docker.com/layers/pyprophet/pyprophet/pyprophet/2.1.10/images/sha256-a6b6bfe767b039321a93212782cf787f3c151a4910bee029af98185e03a60ef5?context=explore), with mergeing all the features into a single file:
```
pyprophet merge --template=lib.pqp --out=Strep.merged.osw osw/*.osw
pyprophet score --in=Strep.merged.osw --classifier=XGBoost --level=ms1ms2 --ss_initial_fdr=0.10 --threads 8
pyprophet peptide --in=Strep.merged.osw --context=run-specific
pyprophet peptide --in=Strep.merged.osw --context=experiment-wide
pyprophet peptide --in=Strep.merged.osw --context=global
pyprophet protein --in=Strep.merged.osw --context=run-specific
pyprophet protein --in=Strep.merged.osw --context=experiment-wide
pyprophet protein --in=Strep.merged.osw --context=global
```

We can export the table now without performing cross-run alignment.   
`pyprophet export --in=Strep.merged.osw --out=Strep.tsv --format=legacy_merged --max_global_peptide_qvalue 0.05 --max_global_protein_qvalue 0.05`

# DIAlignR
We prefer to use progressive alignment for single-column and fewer runs. As, we will get a master chromatogram for each peptide which is helpful for visualization.   

```
library(DIAlignR) # Version 2.3.1
library(data.table)
library(BiocParallel)
dir() # "osw" "xics"
updateParams <- function(params){
  params[["globalAlignmentFdr"]] <- 0.0001
  params[["hardConstrain"]] <- TRUE
  params[["RSEdistFactor"]] <- 4.0
  params[["goFactor"]] <- 1L
  params[["geFactor"]] <- 100L
  params[["gapQuantile"]] <- 0.8
  params[["transitionIntensity"]] <- TRUE
  params[["baseSubtraction"]] <- TRUE
  params[["baselineType"]] <- "vertical_division_min"
  params
}

params <- paramsDIAlignR()
params <- updateParams(params)
BiocParallel::register(BiocParallel::MulticoreParam(workers = 4, log = FALSE, progressbar = TRUE))
```

## MST alignment

`mstAlignRuns(dataPath=".", outFile="StrepMSTAlign", params=params, runs=runs, applyFun=BiocParallel::bplapply)`

## Star alignment
`alignTargetedRuns(dataPath=".", outFile="StrepStarAlign", params=params, runs=runs, applyFun=BiocParallel::bplapply)`

## Progressive alignment
`progAlignRuns(dataPath=".", outFile="StrepProgAlign", params=params, runs=runs, applyFun=BiocParallel::bplapply)`

For downstream analysis, I will analyze progressive aligned results. First, I will filter results based on `mscore`, since a peptide may have multiple charge-states, those signals will be pulled-in if any charge-state below FDR cutoff. Subsequently, we will also map transition IDs to intensities.

```
# Filter based on feature FDR.
df <- read.table("StrepProgAlign.tsv", header = TRUE, sep = "\t", na.strings = c("NA", ""))
# Next line is for signal integration across charges.
df <- dplyr::group_by(df, peptide_id, run) %>%
  dplyr::mutate(m_score = ifelse(is.na(m_score) & any(!is.na(m_score)), min(m_score, na.rm = T), m_score)) %>%
  dplyr::mutate(m_score = min(m_score))
df <- dplyr::filter(df, alignment_rank == 1L & m_score <= 0.025)
df <- df[,c("peptide_id","precursor","run","intensity")]

# Get transition IDs
library(data.table)
query <- "SELECT PRECURSOR.ID AS precursor,
  GROUP_CONCAT(TRANSITION_PRECURSOR_MAPPING.TRANSITION_ID ,';') AS transitionID
  FROM PRECURSOR
  INNER JOIN TRANSITION_PRECURSOR_MAPPING ON PRECURSOR.ID = TRANSITION_PRECURSOR_MAPPING.PRECURSOR_ID 
  WHERE PRECURSOR.DECOY = 0
  GROUP BY precursor;"
con <- DBI::dbConnect(RSQLite::SQLite(), dbname = "osw/Strep.merged.osw")
transitions <- DBI::dbGetQuery(con, query)
DBI::dbDisconnect(con)
transitions <- as.data.table(transitions)
transitions$transitionID <- lapply(transitions$transitionID,function(i) as.integer(strsplit(i,";")[[1]]))
transitions <- transitions[transitions$precursor %in% unique(df$precursor),]
df <- merge(as.data.table(df), transitions, by = "precursor")
df$intensity <- lapply(df$intensity, function(x) as.numeric(strsplit(x, ",")[[1]]))
df <- df[, lapply(.SD, unlist), by = .(peptide_id, precursor, run)]
df <- df[intensity > 0,]
```

## Signal Integration across Runs
For peptides not found in other runs within a certain FDR threshold, DIAlignR creates calculates a peak by mapping retention time boundaries from a run that has the peak. This peak doesn't have `mscore` associated with it, hence, to control their inclusion we use experiment-wide peptide `qvalue` score.  
```
query <- "SELECT SCORE_PEPTIDE.PEPTIDE_ID AS peptide_id,
  RUN.FILENAME AS run,
  SCORE_PEPTIDE.QVALUE AS qvalue
  FROM SCORE_PEPTIDE
  INNER JOIN RUN ON RUN.ID = SCORE_PEPTIDE.RUN_ID
  WHERE SCORE_PEPTIDE.CONTEXT = 'experiment-wide'
  ORDER BY peptide_id;"
con <- DBI::dbConnect(RSQLite::SQLite(), dbname = "osw/Strep.merged.osw")
output <- DBI::dbSendQuery(con, statement = query)
qdf <- DBI::dbFetch(output)
DBI::dbClearResult(output)
DBI::dbDisconnect(con)
qdf <- unique(qdf) # It contains qvalue for each

# Read the DIAlignR output, include peaks without mscore, and filter based on qvalue
df <- read.table(filename, header = TRUE, sep = "\t", na.strings = c("NA", ""), colClasses = colTypes)
df <- dplyr::group_by(df, peptide_id, run) %>%
  dplyr::mutate(m_score = ifelse(is.na(m_score) & any(!is.na(m_score)), min(m_score, na.rm = T), m_score)) %>%
  dplyr::mutate(m_score = min(m_score))
df <- merge(df, qdf)
df <- dplyr::filter(df, alignment_rank == 1L & (m_score <= 0.025 | (is.na(m_score) & qvalue <= 0.025)))
df <- df[,c("peptide_id","precursor","run","intensity")]
```

## Map Proteins to the table
If required, we can add protein names and filter based on 1% global peptide and protein FDR. 
```
query <- "SELECT PEPTIDE_PROTEIN_MAPPING.PEPTIDE_ID AS peptide_id,
PROTEIN.ID AS protein_id,
PROTEIN.PROTEIN_ACCESSION AS accession
FROM PROTEIN
INNER JOIN PEPTIDE_PROTEIN_MAPPING ON PEPTIDE_PROTEIN_MAPPING.PROTEIN_ID = PROTEIN.ID
WHERE PROTEIN.DECOY = 0
ORDER BY peptide_id"
con <- DBI::dbConnect(RSQLite::SQLite(), dbname = "osw/Strep.merged.osw")
proteins <- DBI::dbGetQuery(con, query)
DBI::dbDisconnect(con)
df <- merge(df, proteins,by = "peptide_id", all.x = TRUE)

con <- DBI::dbConnect(RSQLite::SQLite(), dbname = "osw/Strep.merged.osw")
globalPeptide <- DBI::dbGetQuery(con, "SELECT SCORE_PEPTIDE.PEPTIDE_ID AS ID, SCORE_PEPTIDE.QVALUE AS qvalue
 FROM SCORE_PEPTIDE WHERE SCORE_PEPTIDE.CONTEXT = 'global'")
globalProtein <- DBI::dbGetQuery(con, "SELECT SCORE_PROTEIN.PROTEIN_ID AS ID, SCORE_PROTEIN.QVALUE AS qvalue
 FROM SCORE_PROTEIN WHERE SCORE_PROTEIN.CONTEXT = 'global'")
DBI::dbDisconnect(con)
df <- df[df$peptide_id %in% globalPeptide$ID[globalPeptide$qvalue <= 0.01],]
df <- df[df$protein_id %in% globalProtein$ID[globalProtein$qvalue <= 0.01],]
```

Next, we can identify relevant transitions and peptides for each protein and carry-on with our differential expression analysis.   

## Visualize merged chromatograms
Progressive alignment produces chromatograms generated with merging of runs. Since, these merged chromatograms are weighted average of parents, they are useful for spotting elution-peaks as noise will average out.   
From the merging of 0% plasma runs (n=6) and 10% plasma runs(n=5), progressiveAlignment produces chromatograms for hasB peptides. The merged chromatograms and corresponding features are available under `11prog/` directory in [PASS01508](http://www.peptideatlas.org/PASS/PASS01508) repo. Copy the `sqMass` files to `xics` directory to proceed.
```
library(DIAlignR)
library(ggplot2)
peps <- c(18996, 11207, 11315) # Peptide IDs of top3 peptides of hasB protein in the osw file.
params <- paramsDIAlignR()
fileInfo <- getRunNames(dataPath=".", oswMerged=TRUE, params)
precursors <- getPrecursors(fileInfo, oswMerged=TRUE, params[["runType"]], params[["context"]], params[["maxPeptideFdr"]], params[["level"]], params[["useIdentifying"]])
precursors <- precursors[peptide_id %in% peps, ]
temp <- data.frame(runName=paste("master",2:3, sep=''), spectraFile = 'NA.mzML.gz',
                   spectraFileID = rep(bit64::NA_integer64_,2), featureFile='NA.osw',
                   chromatogramFile=paste("./xics/master",2:3, ".chrom.sqMass",sep=''),
                   row.names = paste("master",2:3, sep=''))
fileInfo <- temp
mzPntrs <- getMZMLpointers(fileInfo)
prec2chromIndex <- getChromatogramIndices(fileInfo, precursors, mzPntrs, lapply)
analytes <- precursors$transition_group_id
runs <- fileInfo$runName
XICs <- getXICs4AlignObj(mzPntrs, fileInfo, runs, prec2chromIndex, analytes)
analytes <- names(XICs[[1]])
for(run in c("master2", "master3")){
  for(analyte in analytes){
    if(is.null(XICs[[run]][[analyte]])) next
    xics <- XICs[[run]][[analyte]]
    if(run=="master2"){xics <- lapply(xics, function(xic) cbind("time"=xic[,1], "intensity"=xic[,2]/0.77))} # Normalization factor for 0% plasma
    if(run=="master3"){xics <- lapply(xics, function(xic) cbind("time"=xic[,1], "intensity"=xic[,2]/0.99))} # Normalization factor for 10% plasma
    xics <- smoothXICs(xics, type = "sgolay", kernelLen = 9L, polyOrd = 3L)
    xics <- lapply(xics, function(x) {x[x<0] <- 0; x})
    f <- plotXICgroup(xics, Title = paste(run, analyte))
    f + coord_cartesian(ylim= c(0, 1000)) + theme(panel.grid.minor.x = element_blank(),
                  panel.grid.minor.y = element_blank())
    print(f)
  }
}
```

## Pairwise alignment
By default, we use hybrid method for pairwise chromatogram alignment. Other available methods are `local` and `global`. Local method uses MS/MS chromatgrams only, Gloabl alignment is similar to the [TRIC](https://doi.org/10.1038/nmeth.3954) method. 
```
params <- paramsDIAlignR()
params[["alignType"]] <- "local" # local global hybrid
```

