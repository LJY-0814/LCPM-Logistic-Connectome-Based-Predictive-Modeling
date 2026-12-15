function cfg = config()
%   CONFIG  Configuration of the LCPM pipeline.
%
%   Function: define all file paths, thresholds and random seeds used by the
%   pipeline.
%
%   Required input files:
%     ROISignals MDD/ROISignals_S<site>-<session>-<id>.mat
%         resting-state ROI time series for each subject
%     y-SI MDD.xlsx
%         columns: subject id, binary label, HAMD-17 item 3, HAMD-17 total,
%         sex, age, years of education
%     SRDN ROI.xlsx
%         columns: ROI index, ROI name, MNI x/y/z, functional network

project_root = fileparts(mfilename('fullpath'));
data_root = fileparts(project_root);

cfg.code_dir = project_root;
cfg.data_dir = fullfile(data_root, 'ROISignals MDD');
cfg.label_file = fullfile(data_root, 'y-SI MDD.xlsx');
cfg.roi_table_file = fullfile(data_root, 'SRDN ROI.xlsx');
cfg.output_dir = fullfile(project_root, 'output');

cfg.label_column = 2;
cfg.covariate_columns = [4 5 6 7];
cfg.subject_id_column = 1;

cfg.p_threshold = 0.8;
cfg.class_threshold = 0.50;
cfg.n_iterations = 1000;
cfg.n_folds = 10;
cfg.seed = 0;
cfg.stable_fraction = 1.0;
cfg.high_degree_threshold = 10;

cfg.n_permutations = 1000;
cfg.split_max_attempts = 2000;
cfg.perm_split_max_attempts = 5000;

cfg.sharp_J = 60;
cfg.sharp_K = 5;
cfg.sharp_seed = 20261206;
cfg.sharp_max_half_attempts = 2000;
cfg.sharp_max_inner_attempts = 5000;

cfg.n_workers = 16;
end
