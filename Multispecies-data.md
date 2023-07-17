---
title: "LFQBench MultiSpecies DIAlignR Benchmark"
author: "Justin Sing, University of Toronto"
date: "`r Sys.Date()`"
output:
  html_document:
    code_folding: hide
    df_print: paged
editor_options: 
  chunk_output_type: console
---

# Data

***

Data for the HYE110_TTOF6600_64var experiment (triplicates of Sample A and triplicates of Sample B) can be retrieved from the PRIDE archive with accession [PXD002952](https://www.ebi.ac.uk/pride/archive/projects/PXD002952). The Raw data can be converted to profile mzML format using `MSConvert` from `Proteowizard` with only zlib and gzip compression.

# Peptide Query Parameters

***

The coordinates for targeted and decoy peptides was generated from the ecolihumanyeast_concat_mayu_IRR_cons_openswath_64w_var_curated.tsv file from the PXD002952 archive, the file was converted to a PQP format followed by the addition of decoy using `TargetedFileConverter` and `OpenSwathDecoyGenerator` from `OpenMS`.

# Targeted Data Extraction with OpenSwathWorkflow

***

Targeted extraction was performed for each of the 6 runs using `OpenSwathWorkflow` using the following parameters:

```
OpenSwathWorkflow -in HYE110_TTOF6600_64var_lgillet_I160305_006-Pedro_Sample_B_-_64_variable.mzml \
                  -tr ecolihumanyeast_concat_mayu_IRR_cons_openswath_64w_var_curated_decoy.pqp \
                  -tr_irt hroest_DIA_iRT.TraML \
                  -out_osw HYE110_TTOF6600_64var_lgillet_I160305_006-Pedro_Sample_B_-_64_variable.osw \
                  -out_chrom HYE110_TTOF6600_64var_lgillet_I160305_006-Pedro_Sample_B_-_64_variable.chrom.mzML \
                  -threads 10 \
                  -readOptions cacheWorkingInMemory -tempDirectory /tmp -batchSize 1000 \
                  -min_upper_edge_dist 1 \
                  -mz_extraction_window 30 -mz_extraction_window_unit ppm \
                  -mz_extraction_window_ms1 50 -mz_extraction_window_ms1_unit ppm \
                  -rt_extraction_window 600 -extra_rt_extraction_window 100 \
                  -Scoring:TransitionGroupPicker:background_subtraction original \
                  -min_rsq 0.95 -min_coverage 0.6
```

The **HYE110_TTOF6600_64var_lgillet_I160305_006-Pedro_Sample_B_-_64_variable.chrom.mzML** was converted to the sqMass format using `OpenSwathMzMLFileCacher` with no lossy_compression.

# Statistical Validation with PyProphet

***

Statistical valdiation was performed using `PyProphet` using the following parameters:

## Merge 6 individual Runs into a Single OSW

```
pyprophet merge --template ecolihumanyeast_concat_mayu_IRR_cons_openswath_64w_var_curated_decoy.pqp --out merged.osw openswath/*.osw
```

## Peak Scoring

```
pyprophet score --classifier=XGBoost --in merged.osw --level=ms1ms2 --xeval_num_iter=3 --ss_initial_fdr=0.2 --ss_iteration_fdr=0.01 --threads=10
```

## Peptide and Protein Context Inference

```
pyprophet peptide --context=experiment-wide --in merged.osw
pyprophet peptide --context=global --in merged.osw
pyprophet protein --context=global --in merged.osw
```

# DIAlignR XIC Peak Alignment

***

Alignment of the XICs using DIAlginR was done using the following docker image `docker://singjust/dialignr:alignment_map` and the following parameters:

```
Rscript --verbose /alignTargetedRunsParallel_cli.R --dataPath=$cache --oswMerged=TRUE --params=context:experiment-wide,maxPeptideFdr:0.05,maxFdrQuery:0.05,baseSubtraction:TRUE,globalAlignment:loess --applyFun=BiocParallel::bplapply --regBioCP='BiocParallel::register(BiocParallel::MulticoreParam(workers={threads},progressbar=TRUE))'
```

# Analysis of Unaligned and Aligned Results

***

## Required Libraries
```{r echo=TRUE, message=FALSE, warning=FALSE}
library(data.table)
library(dplyr)
library(ggplot2)
library(ggvenn)
library(ggh4x)
library(ggrepel)
library(ggbreak)
library(cowplot)
library(car)
library(purrr)
library(broom)
library(gt)
```

## Input parameters
```{r echo=TRUE, message=FALSE, warning=FALSE}
# Accessing parameters
if ( !interactive() ){
    input_directory <- params$param1
    method_order <-  params$param2
    common_file_name_part <- params$param3
} else {
    # setwd("/Users/justinsing/Desktop/LFQbench/PXD002952/")
    # input_directory <- "/Users/justinsing/Desktop/LFQbench/PXD002952/input_for_comparison/proteins/"
    setwd("/media/justincsing/ExtraDrive1/Documents2/Roest_Lab/Github/PXD002952")
    input_directory <- "/media/justincsing/ExtraDrive1/Documents2/Roest_Lab/Github/PXD002952/input_for_comparison/proteins/"
    # method_order <-  "unalign,staralign,progalign"
    method_order <- "unalign_0point01,unalign_0point05,unalign_0point075,unalign_0point1,unalign_0point15,unalign_0point2,unalign_0point25,staralign_0point01,staralign_0point05,staralign_0point075,staralign_0point1,staralign_0point15,staralign_0point2,staralign_0point25"
    method_order <-  strsplit(method_order, ",")[[1]]
    common_file_name_part <- "_hye110_ttof6600_proteins_LR_AvB.csv"
     # common_file_name_part <- "_hye110_ttof6600_peptides_LR_AvB.csv"
}


# Display log message with input parameters
cat("Info: Input directory: ", input_directory, "\n", file = "log.txt", append = T)
cat("Info: Method order: ", method_order, "\n", file = "log.txt", append = T)
cat("Info: Common filename suffix: ", common_file_name_part, "\n", file = "log.txt", append = T)

# Get the list of CSV files in the directory
csv_files <- list.files(input_directory, pattern = "*.csv", full.names = TRUE)
cat("Info: files - ", csv_files, "\n", file = "log.txt", append = T)

# Read data
data_tables <- lapply(csv_files, function(file){cat("Reading in: ", file, "\n", file = "log.txt", append = T);fread(file)})
names(data_tables) <- gsub(common_file_name_part, "", basename(csv_files))


# Merge
dt_comb <- rbindlist(data_tables, idcol = "method")
dt_comb$method <- factor(dt_comb$method, levels = method_order)
cat("Info: Methods found- ", unique(as.character(dt_comb$method))[unique(dt_comb$method)], "\n", file = "log.txt", append = T)
```

## Change in Quantification Events
```{r fig.height=8.5, fig.width=11, message=FALSE, warning=FALSE}
# Read in data ----
# Aligned data
dt <- fread("dialignr_star/OpenSWATH_dialignr.tsv")
# Unaligned data
dt2 <- fread("OpenSWATH_merged_0point05/OpenSWATH_merged_0point05.tsv")

# Filter data and wrangle data ----
dt %>%
    dplyr::filter(m_score <= 0.05 & alignment_rank==1) %>%
    dplyr::mutate(sample_group= gsub("HYE110_TTOF6600_64var_lgillet_I160305_(00[0-9])-Pedro_(Sample_[AB])_-_64_variable$", "\\2", filename),
                  run_num= gsub("HYE110_TTOF6600_64var_lgillet_I160305_(00[0-9])-Pedro_(Sample_[AB])_-_64_variable$", "\\1", filename)) %>%
    dplyr::mutate(species = gsub(".*_([HUMANECOLIYEAS8]+)$", "\\1", ProteinName)) %>%
    dplyr::select(sample_group, run_num, species, FullPeptideName, ProteinName, Charge, RT, leftWidth, rightWidth, Intensity) -> dialignr_dt

dt2 %>%
    dplyr::filter(m_score <= 0.05 & peak_group_rank==1) %>%
    dplyr::mutate(sample_group= gsub(".*[/]HYE110_TTOF6600_64var_lgillet_I160305_(00[0-9])-Pedro_(Sample_[AB])_-_64_variable.mzML.gz$", "\\2", filename),
                  run_num= gsub(".*[/]HYE110_TTOF6600_64var_lgillet_I160305_(00[0-9])-Pedro_(Sample_[AB])_-_64_variable.mzML.gz$", "\\1", filename)) %>%
    dplyr::mutate(species = gsub(".*_([HUMANECOLIYEAS8]+)$", "\\1", ProteinName)) %>%
    dplyr::select(sample_group, run_num, species, FullPeptideName, ProteinName, Charge, RT, leftWidth, rightWidth, Intensity) -> unalign_dt

# Merge unaligned and aligned data ----
quant_comp_dt <- merge(unalign_dt, dialignr_dt, by=c('sample_group', 'run_num', 'species', 'FullPeptideName', 'ProteinName', 'Charge'), suffixes = c("_unalign", "_align"), all = T)
quant_comp_dt <- quant_comp_dt[!grepl("DECOY", ProteinName), ]

# Assign quantification changing events ----
quant_comp_dt %>%
  mutate(RT_change = if_else(is.na(RT_align), NA, RT_unalign != RT_align),
         Width_change = if_else(is.na(leftWidth_align), NA, leftWidth_unalign != leftWidth_align | rightWidth_unalign != rightWidth_align)) %>%
  dplyr::mutate(RT_change = ifelse(RT_change==TRUE & !is.na(RT_change), "Peak\nReassigned", RT_change) ) %>%
  dplyr::mutate(RT_change = ifelse(RT_change=="FALSE" & !is.na(RT_change), "Peak Did\nnot Change", RT_change) ) %>%
  dplyr::mutate(RT_change = ifelse(is.na(RT_change) & is.na(RT_align), "Peak Removed\nby Alignment", RT_change) ) %>%
  dplyr::mutate(RT_change = ifelse(is.na(RT_change) & is.na(RT_unalign), "Peak Added\nby Alignment", RT_change) ) -> quant_comp_dt
quant_comp_dt$RT_change <- factor(quant_comp_dt$RT_change, levels = c("Peak Did\nnot Change", "Peak\nReassigned", "Peak Removed\nby Alignment", "Peak Added\nby Alignment"))

# Generate plot ----
ggplot(quant_comp_dt, aes(x = RT_change, fill = species)) +
  geom_bar(color = "black", width = 0.7, position = position_dodge(width = 0.9)) +
  stat_count(
    geom = "text",
    aes(label = paste0(sprintf("%.2f", ..count.. / sum(..count..) * 100), "%")),
    vjust = -0.5, size = 5, color = "black", position = position_dodge(width = 0.9)
  ) +
  scale_fill_manual(
    values = c("#1B9E77", "#D95F02", "#7570B3"),  # Customize the colors
    labels = c("ECOLI", "HUMAN", "YEAST")  # Change the legend labels
  ) +
  # scale_y_cut(breaks = c(5000), which = c(1), scales = c(1)) +
  scale_y_break(breaks = c(4000, 46000), scales = "free", space = 0.2) +
  labs(x = "Quantitation Event", y = "# Peaks (5% Quantitation Cutoff)", fill = "Species") +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 16),
    axis.text = element_text(size = 16),
    axis.title = element_text(size = 17),
    axis.title.x = element_blank(),
    legend.title = element_text(size = 17),
    legend.text = element_text(size = 16),
    legend.position = "bottom")  + 
  ylim(c(0, 100000))

# Save plot ----
ggsave("figures/alignemnt_quantitation_changing_events_by_species.png", width = 11, height = 8.5, bg="white")
ggsave("figures/alignemnt_quantitation_changing_events_by_species.svg", width = 11, height = 8.5, bg="white")
```

## Scatter plot of log ratios
```{r fig.height=8, fig.width=11}
# Get precursors that had changign events for a cleaner scatter plot ----
quant_changed_events <- quant_comp_dt[RT_change!="Peak Did\nnot Change"]

# Filter for 5% data and for changed quantified precursors ----
dt_comb %>%
   dplyr::filter(entry %in% unique(quant_changed_events$ProteinName)) %>%
    dplyr::filter(method %in% c("unalign_0point05", "staralign_0point05")) -> dt_comb_0point05_fdr
dt_comb_0point05_fdr$method <- factor(dt_comb_0point05_fdr$method, levels = c("unalign_0point05", "staralign_0point05"))
dt_comb_0point05_fdr %>%
  dplyr::arrange(method) -> dt_comb_0point05_fdr

# Generate plot ----
# Make scatter plot
ggplot(dt_comb_0point05_fdr, aes(x=log2(sample2means), y=logratio, shape=species, fill=method)) +
  geom_point(aes(shape=species, fill=method), size = 3, alpha = 0.5, col="black") +
    scale_shape_manual(values=c(22, 21, 24)) +
    scale_fill_brewer(palette="Dark2", labels=c("unalign", "align")) +
    geom_hline(yintercept = c(0, 3.321928, -3.321928), linetype = "dashed", color = "black", linewidth=1) +
    labs(x =expression("Log"[2] * bgroup("(", "B", ")") ), y = expression("Log"[2] * bgroup("(", frac("A", "B"), ")") ) ) +
    ggtitle("Mean Values with Standard Deviation") +
    guides(fill=guide_legend(override.aes = list(fill = c("#1B9E77", "#D95F02"), col = c("#1B9E77", "#D95F02"))), col=guide_legend(override.aes = list(fill="white", col = c("#1B9E77", "#D95F02")))) +
    theme_minimal() +
    theme( plot.title = element_blank(),
          axis.title = element_text(size = 18),
          axis.text = element_text(size = 17),
          legend.position = "bottom",
          legend.title = element_blank(),
          legend.text = element_text(size = 17),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          panel.background = element_rect(fill = "white"),
          plot.background = element_rect(fill = "white"),
          plot.margin = margin(0.5,0.5,0.5,0.5, "cm")) +
    annotate("label",x=7.2,y=3.321928,label="YEAST", size=6) +
    annotate("label",x=7.45,y=0,label="HUMAN", size=6) +
    annotate("label",x=7.2,y=-3.321928,label="ECOLI", size=6) +
    coord_cartesian(xlim = c(7, 24.5), clip = "off")  -> p

# Make boxplots for right margin
p2 <- ggplot(dt_comb_0point05_fdr, aes(x=species, y=logratio, fill=method)) +
    geom_boxplot(color = "black", width = 0.6, outlier.shape = NA) +
    geom_hline(yintercept = c(0, 3.321928, -3.321928), linetype = "dashed", color = "black", linewidth=1) +
    scale_color_brewer(palette="Dark2", labels = c("unalign 5% FDR", "align 5% FDR")) +
    scale_fill_brewer(palette="Dark2", labels = c("unalign 5% FDR", "align 5% FDR")) +
    theme_void() +
    guides(col="none", fill="none") +
    theme(plot.margin = margin(0.5,0.5,0.5,0.5, "cm"))

# create the combined plot
combined_plot <- p %>% insert_yaxis_grob(., p2, position = "right")

# show the result
ggdraw(combined_plot)

# Save plot ----
ggsave("./figures/expected_log_ratios_dispersion_scatter.png", width = 11, height = 7, bg="white")
ggsave("./figures/expected_log_ratios_dispersion_scatter.svg", width = 11, height = 7, bg="white")
```

## Deviation from True Mean
```{r message=FALSE, warning=FALSE, include=FALSE}
dt_comb %>%
    dplyr::group_by(method, species) %>%
    dplyr::summarise(mean=mean(logratio),
                     sd=sd(logratio)) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(FDR = as.numeric(gsub("^\\w+_(0)point(0?)(\\d)", "\\1.\\2\\3", method)) * 100,
                  method = gsub("^(\\w+)_(0)point(0?)(\\d).*", "\\1", method),
                  group=paste(method, species, sep="_")) -> dt_comb_summarise
dt_comb_summarise$method <- factor(dt_comb_summarise$method, levels = c("unalign", "staralign"))
```

```{r fig.height=7, fig.width=10}

expected_log_ratios <- data.frame(species=c("YEAST", "HUMAN", "ECOLI"), expected_ratio= c(3.321928, 0, -3.321928))

dt_comb_summarise %>%
  dplyr::rowwise() %>%
  dplyr::mutate(deviation_from_expected = mean - expected_log_ratios$expected_ratio[expected_log_ratios$species==species]) -> dt_comb_summarise

ggplot(dt_comb_summarise, aes(x=FDR, y=deviation_from_expected, col=method, group=group)) +
  geom_line(alpha = 0.8, size=2) +
    geom_point(size = 4, alpha = 0.8) +
    scale_color_manual(values = c("#1B9E77", "#D95F02"), labels=c("unalign", "align")) +
   geom_hline(yintercept = c(0), linetype = "dashed", color = "darkred", linewidth=1) +
    # scale_y_break(breaks = c(0.05, 0.3), scales = "free", space = 0.2) +
    # scale_y_break(breaks = c(0.004, 0.04), scales = 0, space = 0, ticklabels = 0) +
    # # scale_y_break(breaks = c(0.0025, 0.003), scales = "free", space = 0.2) +
    # scale_y_break(breaks = c(-0.003, -0.04), scales = 0, space = 0, ticklabels = 0) +
    # scale_y_break(breaks = c(-0.05, -0.3), scales = "free", space = 0.2) 
    # scale_y_cut(breaks = c(-0.25, -0.0035, 0.0015, 0.25), which = c(1, 2, 3, 4, 5), scales = c(2, 0, 2, 0, 2), space=0.2, expand = expansion(mult = 0, add = 0)) +
    # scale_y_cut(breaks = c(-2.35, 2.35), which = c(1,2, 3), scales=c(3, 2, 3), space=0.2, expand = expansion(mult = 0, add = 0)) +
    # labs(x = "FDR (%)", y = expression("Mean Log"[2] * bgroup("(", frac("A", "B"), ")") * " ± Std" )) +
    labs(x = "Quantitation Cutoff", y = "Log2 Deviation From True Mean" ) +
    ggtitle("Mean Values with Standard Deviation") +
    theme_minimal() +
    theme( plot.title = element_blank(),
          # plot.title = element_text(size = 18, face = "bold"),
          axis.title = element_text(size = 17),
          axis.text = element_text(size = 15),
          legend.position = "bottom",
          legend.title = element_blank(),
          legend.text = element_text(size = 16),
          # panel.grid.major = element_blank(),
          # panel.grid.minor = element_blank(),
          plot.margin = margin(0.5,2.5,0.5,0.5, "cm")
          # panel.background = element_rect(fill = "white"),
          # plot.background = element_rect(fill = "white"),
          ) +
    annotate("label",x=27,y=0.45,label="YEAST", size=5) +
    annotate("label",x=27,y=-0.0007,label="HUMAN", size=5) +
    annotate("label",x=27,y=-0.45,label="ECOLI", size=5) +
    coord_cartesian(xlim = c(1, 25), clip = "off")

ggsave("./figures/avg_deviation_from_true_mean_fdr_iteration.png", width = 11, height = 7, bg="white")
ggsave("./figures/avg_deviation_from_true_mean_fdr_iteration.svg", width = 11, height = 7, bg="white")
```

## XIC Example

### Helper Functions
```{r message=FALSE, warning=FALSE}
#' Get peptide data from osw file
#'
#' Retrieves peptide data from an OpenSWATH (OSW) file based on the given peptide and charge.
#'
#' @param osw_file Character string specifying the path to the OpenSWATH file.
#' @param peptide Character string specifying the peptide sequence.
#' @param charge Integer specifying the charge of the peptide.
#'
#' @return A data frame containing the retrieved peptide data.
#'
#' @examples
#' osw_file <- "path/to/osw/file.osw"
#' peptide_data <- get_peptide_data(osw_file, "PEPTIDE", 2)
#'
get_peptide_data <- function(osw_file, peptide, charge) {
  osw_conn <- DBI::dbConnect(RSQLite::SQLite(), osw_file)
  query <- sprintf("SELECT 
                     PRECURSOR.ID AS precursor_id, 
                     PEPTIDE.ID AS peptide_id, 
                     TRANSITION.ID AS transition_id,
                     PEPTIDE.MODIFIED_SEQUENCE AS FullPeptideName, 
                     PRECURSOR.CHARGE AS Charge,
                     TRANSITION.ANNOTATION AS annotation
                   FROM PRECURSOR 
                     INNER JOIN PRECURSOR_PEPTIDE_MAPPING ON PRECURSOR_PEPTIDE_MAPPING.PRECURSOR_ID = PRECURSOR.ID 
                     INNER JOIN PEPTIDE ON PEPTIDE.ID = PRECURSOR_PEPTIDE_MAPPING.PEPTIDE_ID
                     INNER JOIN TRANSITION_PRECURSOR_MAPPING ON TRANSITION_PRECURSOR_MAPPING.PRECURSOR_ID = PRECURSOR.ID
                     INNER JOIN TRANSITION ON TRANSITION.ID = TRANSITION_PRECURSOR_MAPPING.TRANSITION_ID
                   WHERE PEPTIDE.MODIFIED_SEQUENCE = '%s' AND
                         PRECURSOR.CHARGE = %s", peptide, charge)
  peptide_data <- DBI::dbGetQuery(osw_conn, query)
  return(peptide_data)
}

#' Get Chromatogram Data from XICS File
#'
#' This function retrieves chromatogram data from an XICS file based on the provided peptide data.
#'
#' @param xics_file Path to the XICS file.
#' @param peptide_data A data frame containing peptide data with the following columns:
#'   \itemize{
#'     \item \code{transition_id}: The transition ID.
#'   }
#'
#' @return A data frame containing the chromatogram data.
#'
#' @import DBI
#' @import RSQLite
#' @importFrom data.table rbindlist
#' @importFrom Rcompression uncompress
#' @importFrom RMSNumpress decodeLinear decodeSlof
#'
#' @examples
#' peptide_data <- data.frame(transition_id = c(1, 2, 3))
#' get_chromatogram("path/to/xics/file.db", peptide_data)
#'
get_chromatogram <- function(xics_file, peptide_data) {
  xic_conn <- DBI::dbConnect(RSQLite::SQLite(), xics_file)
  
  query <- sprintf("SELECT  
                    CHROMATOGRAM_ID,
                    NATIVE_ID as transition_id,
                    COMPRESSION,
                    DATA_TYPE,
                    DATA
                    FROM DATA 
                    INNER JOIN CHROMATOGRAM ON CHROMATOGRAM.ID = DATA.CHROMATOGRAM_ID 
                    WHERE CHROMATOGRAM.NATIVE_ID in (%s)", paste(peptide_data$transition_id, collapse = ", "))
  
  data <- DBI::dbGetQuery(xic_conn, query)
  
  res <- list()
  
  for (row in seq(1, nrow(data))) {
    data_row <- data[row,]
    return_id <- data_row$transition_id
    
    if (data_row$COMPRESSION == 5) {
      result <- tryCatch({
        result <- RMSNumpress::decodeLinear(as.raw(Rcompression::uncompress(data_row$DATA[[1]], asText = FALSE)))
      }, error = function(e) {
        warning(sprintf("Was unable to decode np-linear data for chromatogram_id: %s.\nThis is most likely because the encoded data is small.\nOriginal error: %s", data_row$CHROMATOGRAM_ID, e$message))
        return("Empty Chromatogram!")
      })
    }
    
    if (data_row$COMPRESSION == 6) {
      result <- tryCatch({
        result <- RMSNumpress::decodeSlof(as.raw(Rcompression::uncompress(data_row$DATA[[1]], asText = FALSE)))
      }, error = function(e) {
        warning(sprintf("Was unable to decode np-slof data for chromatogram_id: %s.\nThis is most likely because the encoded data is small.\nOriginal error: %s", data_row$CHROMATOGRAM_ID, e$message))
        return("Empty Chromatogram!")
      })
    }
    
    if (data_row$COMPRESSION == 1) {
      result <- tryCatch({
        result <- as.raw(Rcompression::uncompress(data_row$DATA[[1]], asText = FALSE))
        result <- readBin(result, "numeric", length(result) / 8, NA_real_, TRUE)
      }, error = function(e) {
        warning(sprintf("Was unable to decode np-slof data for chromatogram_id: %s.\nThis is most likely because the encoded data is small.\nOriginal error: %s", data_row$CHROMATOGRAM_ID, e$message))
        return("Empty Chromatogram!")
      })
    }
    
    if (data_row$DATA_TYPE == 1) {
      res[[as.character(return_id)]]["int"] <- list(result)
    } else if (data_row$DATA_TYPE == 2) {
      res[[as.character(return_id)]]["rt"] <- list(result)
    } else {
      stop("Only expected RT or Intensity data for chromatogram")
    }
  }
  
  chrom_data <- rbindlist(res, idcol = "transition_id")
  
  return(chrom_data)
}

#' Plot Chromatogram
#'
#' This function plots the chromatogram for a given peptide and charge.
#'
#' @param osw_file Path to the OpenSWATH results file (osw).
#' @param xics_files Character vector of paths to the XICs files (chrom.sqMass).
#' @param species_composition_mapping A data frame containing the mapping of species to sample_group and composition.
#' @param peptide The peptide of interest.
#' @param charge The charge state of the peptide.
#' @param verbose Verbosity
#'
#' @return None (plots will be displayed and saved as PNG and SVG files).
#'
#' @examples
#' osw_file <- "path/to/osw/file.osw"
#' xics_files <- c("path/to/xics/file1.chrom.sqMass", "path/to/xics/file2.chrom.sqMass")
#' peptide <- "your_peptide"
#' charge <- "your_charge"
#' plot_chromatogram(osw_file, xics_files, peptide, charge)
#'
#' @import ggplot2
#' @import data.table
#' @import parallel
#' @importFrom dplyr filter select mutate
#' @importFrom ggnewscale new_scale_color
#' @importFrom gridExtra ggsave
#' @importFrom ggplot2 geom_line geom_vline labs scale_color_manual facet_wrap ggtitle theme_minimal theme element_text guides
#' @importFrom data.table rbindlist
plot_chromatogram <- function(osw_file, xics_files, unalign_dt, dialignr_dt, species_composition_mapping, peptide, charge, verbose=0, custom_labeller="label_value", ...) {
  # Merge feature table and chromatogram data
  if (verbose==10) {message(sprintf("Info: Getting feature data for %s_%s", peptide, charge))}
  feature_table <- merge(
    unalign_dt %>%
      dplyr::filter(FullPeptideName == peptide & Charge == charge),
    dialignr_dt %>%
      dplyr::filter(FullPeptideName == peptide & Charge == charge),
    by = c("sample_group", "run_num", "species", "FullPeptideName", "ProteinName", "Charge"),
    suffixes = c("_unalign", "_align"), all = TRUE
  ) %>%
    dplyr::select(sample_group, run_num, species, FullPeptideName, ProteinName, Charge, RT_unalign, RT_align, leftWidth_unalign, rightWidth_unalign, leftWidth_align, rightWidth_align, Intensity_unalign, Intensity_align)
  
  # Get peptide data
  if (verbose==10) {message(sprintf("Info: Getting peptide data for %s_%s", peptide, charge))}
  peptide_data <- get_peptide_data(osw_file, peptide, charge)
  
  # Get chromatogram data
  if (verbose==10) {message(sprintf("Info: Getting chromatogram data for %s_%s for %s files", peptide, charge, length(xics_files)))}
  chrom_data_list <- parallel::mclapply(xics_files, function(file) {
    get_chromatogram(file, peptide_data)
  }, mc.cores = parallel::detectCores() - 2)
  
  names(chrom_data_list) <- basename(xics_files)
  
  chrom_data <- rbindlist(chrom_data_list, idcol = "run")
  
  chrom_data %>%
    dplyr::mutate(
      sample_group = gsub("HYE110_TTOF6600_64var_lgillet_I160305_(00[0-9])-Pedro_(Sample_[AB])_-_64_variable.chrom.sqMass$", "\\2", run),
      run_num = gsub("HYE110_TTOF6600_64var_lgillet_I160305_(00[0-9])-Pedro_(Sample_[AB])_-_64_variable.chrom.sqMass$", "\\1", run),
      run = paste(sample_group, run_num, sep = "_")
    ) -> chrom_data
  
  chrom_data <- merge(
    chrom_data,
    peptide_data %>% mutate(transition_id = as.character(transition_id)) %>% dplyr::select(transition_id, annotation),
    by = "transition_id", all = TRUE
  )
  
  chrom_feature_data <- merge(feature_table, chrom_data, by = c("sample_group", "run_num"), all = TRUE)
  chrom_feature_data$species[is.na(chrom_feature_data$species)] <- chrom_feature_data$species[!is.na(chrom_feature_data$species)][1]
  
  chrom_feature_data <- merge(
    species_composition_mapping,
    chrom_feature_data,
    by = c("sample_group", "species"),
    all.x = FALSE,
    all.y = TRUE
  ) %>%
    dplyr::mutate(run_label = sprintf("%s (%s%%) | run: %s", sample_group, composition, run_num))
  
  chrom_feature_data %>%
    dplyr::mutate(run_label = ifelse(run_label=="Sample_A (30%) | run: 001", "Peak with 5% Quantitation Cutoff Remained the Same", "Incorrect Peak with 5% Quantitation Cutoff Removed")) -> chrom_feature_data
  chrom_feature_data$run_label <- factor(chrom_feature_data$run_label, levels = c("Peak with 5% Quantitation Cutoff Remained the Same", "Incorrect Peak with 5% Quantitation Cutoff Removed"))
  
  # Define colorblind-friendly colors
  color_palette <- c("#0072B2", "#E69F00", "#009E73", "#F0E442", "#56B4E9", "#D55E00", "#CC79A7", "#999999")
  
  chrom_feature_data %>%
    dplyr::filter((rt > leftWidth_unalign & rt < rightWidth_unalign) | (rt > leftWidth_align & rt < rightWidth_align)) %>%
    dplyr::filter(int == max(int)) %>%
    dplyr::pull(int) -> max_int
  if (length(max_int) > 1){
    max_int <- max_int[1]
  }
  
  if (verbose==10) {message(sprintf("Info: Setting plot y-limits: c(0, %s)", max_int))}
  
  p <- ggplot(chrom_feature_data, aes(x = rt, y = int)) +
    # geom_line(size = 0.5, aes(col = annotation)) +
    geom_line(size = 0.5, aes(group = annotation), col = "grey10") +
    scale_color_manual(values = color_palette) +
    ggnewscale::new_scale_color() +
    geom_vline(aes(xintercept = leftWidth_unalign, col = "unalign"), linetype = "solid", size = 1) +
    geom_vline(aes(xintercept = rightWidth_unalign, col = "unalign"), linetype = "solid", size = 1) +
    geom_vline(aes(xintercept = leftWidth_align, col = "align"), linetype = "dashed", size = 1) +
    geom_vline(aes(xintercept = rightWidth_align, col = "align"), linetype = "dashed", size = 1) +
    scale_color_manual(labels = c("Aligned", "Unaligned"), values = c("#0072B2", "#E69F00")) +
    facet_wrap(~ run_label, ncol = 1, labeller = custom_labeller) +
    ggtitle(paste("Species:", ifelse(unique(chrom_feature_data$species)=="YEAS8", "YEAST", unique(chrom_feature_data$species)), " | Peptide:", peptide, " | Charge:", charge)) +
    # labs(x = "Retention Time", y = "Intensity", color_new = "Annotation", color = "Peak Boundaries") +
    labs(x = "Retention Time", y = "Intensity", color = "Peak Boundaries") +
    ylim(c(0, max_int + 500)) +
    guides(col = guide_legend(reverse = TRUE, nrow = 1)) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 11, face = "bold"),
      legend.position = "bottom",
      legend.title = element_text(size=9),
      legend.text = element_text(size=8),
      panel.spacing = unit(0.5, "lines"),
      strip.background = element_blank(),
      strip.text = element_text(size = 10, face = "bold")
    ) +
    coord_cartesian(...)
  
  # print(p)
  if (verbose==10) {message(sprintf("Info: Saving plot for %s_%s in supplement_plots/", peptide, charge))}
  ggsave(sprintf("supplement_plots/XIC_%s_%s.png", peptide, charge), p, width = 11, height = 8, bg="white")
  ggsave(sprintf("supplement_plots/XIC_%s_%s.svg", peptide, charge), p, width = 11, height = 8, bg="white")
  return(p)
}

```

### Yeast Peptide Example
```{r fig.height=7, fig.width=10, message=FALSE, warning=FALSE}
species_composition_mapping <- data.frame(
  "species" = c("HUMAN", "YEAS8", "ECOLI"),
  "Sample_A" = c(67, 30, 3),
  "Sample_B" = c(67, 3, 30)
)

species_composition_mapping %>%
  tidyr::pivot_longer(cols = c(Sample_A, Sample_B), names_to = "sample_group", values_to = "composition") -> species_composition_mapping

xics_files <- list.files("xics/", "*.sqMass", full.names = T)
osw_file <- "./merged.osw"

peptide <- "AVILTGETHK" # This is the best example so far
charge <- 2

xic_plot <- plot_chromatogram(osw_file = osw_file, xics_files[c(1,6)], unalign_dt[run_num %in% c("001","006"), ], dialignr_dt[run_num %in% c("001", "004", "006"), ], species_composition_mapping = species_composition_mapping, peptide = peptide, charge = charge[1], verbose = 10, xlim=c(1780, 2100))

data_label = data.frame(rt = 2054, int = 380, run_label = "Incorrect Peak with 5% Quantitation Cutoff Removed", label ="Peak Removed\nPost Alignment" )
data_label$run_label <- factor(data_label$run_label, levels = c("Peak with 5% Quantitation Cutoff Remained the Same", "Incorrect Peak with 5% Quantitation Cutoff Removed"))

data_label2 = data.frame(rt = c(2070, 2070), int = c(1755, 1755), run_label = c("Peak with 5% Quantitation Cutoff Remained the Same", "Incorrect Peak with 5% Quantitation Cutoff Removed"), label = c("30% Yeast Sample", "3% Yeast Sample") )
data_label2$run_label <- factor(data_label2$run_label, levels = c("Peak with 5% Quantitation Cutoff Remained the Same", "Incorrect Peak with 5% Quantitation Cutoff Removed"))

xic_plot + 
  ggrepel::geom_label_repel(data=data_label, aes(x = rt, y = int, label = label),
             hjust = 1.9, vjust = -1.5, label.size = 0, segment.color = "black",
             segment.size = 0.5, segment.alpha = 0.5, arrow = arrow(length = unit(0.02, "npc"))) +
  geom_label(data=data_label2, aes(x = rt, y = int, label = label)) -> xic_plot

ggsave(sprintf("figures//XIC_%s_%s.png", peptide, charge), xic_plot, width = 7, height = 5, bg="white")
ggsave(sprintf("figures/XIC_%s_%s.svg", peptide, charge), xic_plot, width = 7, height = 5, bg="white")

xic_plot
```

