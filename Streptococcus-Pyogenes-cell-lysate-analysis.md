[OpenSWATH (v 2.6.0)](https://hub.docker.com/layers/openms/executables/latest/images/sha256-84191d62898dc940ccfb208d5e64329f540cb84a84eea89ee4de02833f2d76b4?context=explore) is ran as following:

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

Next, we scored the features using pyProphet. We first merge all the features into a single file:
