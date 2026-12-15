%MAIN  Run the full LCPM pipeline.
%
%   Function: run the five analysis steps in order.
%
%   Required input files:
%     ROISignals MDD/ROISignals_S<site>-<session>-<id>.mat
%     y-SI MDD.xlsx
%     SRDN ROI.xlsx

cfg = config();
step1_prepare_data(cfg);
step2_main_analysis(cfg);
step3_permutation_test(cfg);
step4_network_analysis(cfg);
step5_virtual_lesion(cfg);
