# LCPM: Logistic Connectome-Based Predictive Modeling

MATLAB code for predicting suicide risk in patients with major depressive
disorder from resting-state functional connectivity.

## Steps

1. `step1_prepare_data.m` loads the inputs, computes Fisher-z edge features,
   and generates the fixed label-stratified 10-fold splits and the split-half
   splits. Output: `output/prepared_data.mat`.
2. `step2_main_analysis.m` runs 1,000 repetitions of label-stratified 10-fold
   cross-validation at the fixed edge-selection threshold and reports AUC and
   classification metrics. Outputs: `main_results.mat`,
   `main_summary.csv`, `main_per_repetition.csv`.
3. `step3_permutation_test.m` runs 1,000 label permutations with one 10-fold
   cross-validation each and computes the add-one corrected p value. Outputs:
   `permutation_results.mat`, `permutation_summary.csv`,
   `permutation_per_permutation.csv`.
4. `step4_network_analysis.m` counts edge selection over all 10,000 training
   folds, keeps the edges selected in every fold (100% consistently selected), and
   summarizes their node degrees and within- and between-network counts.
   Outputs: `stable_networks.mat`, `stable_edges.csv`, `node_degree.csv`,
   `network_pairs.csv`, `high_degree_rois.csv`, `network_summary.csv`.
5. `step5_virtual_lesion.m` removes each functional network in turn and
   compares the complete and lesioned models on identical split-half folds
   with the repeated score test, 95% confidence intervals and
   Benjamini-Hochberg correction. Outputs: `lesion_results.mat`,
   `lesion_summary.csv`, `lesion_fold_auc.csv`.

Run `main` to execute all five steps in order, or run the step scripts one at a
time.

## Files

```
LCPM/
|-- main.m                  
|-- config.m                 
|-- lcpm_core.m              
|-- step1_prepare_data.m
|-- step2_main_analysis.m
|-- step3_permutation_test.m
|-- step4_network_analysis.m
|-- step5_virtual_lesion.m
|-- README.md
`-- LICENSE
```
