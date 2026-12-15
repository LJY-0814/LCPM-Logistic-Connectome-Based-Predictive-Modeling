function out = step1_prepare_data(cfg)
%   STEP1_PREPARE_DATA  Build the analysis data and the fixed split sets.
%
%   Function: load the connectivity data, labels, covariates and ROI table,
%   compute Fisher-z edge features, and generate the label-stratified 10-fold
%   splits and the split-half splits used by the later steps.
%
%   Required input files:
%     ROISignals MDD /ROISignals_S<site>-<session>-<id>.mat
%     y-SI MDD.xlsx
%     SRDN ROI.xlsx
%
%   Output file:
%     output/prepared_data.mat

if nargin < 1
    cfg = config();
end

[conn, y, covariates, roi_info, subject_ids, site] = lcpm_core.load_data(cfg);
[x_edges, geom] = lcpm_core.prepare_edges(conn);
clear conn

splits = lcpm_core.make_label_splits(y, site, covariates, ...
    cfg.n_iterations, cfg.n_folds, cfg.seed, cfg.split_max_attempts);

sharp_splits = lcpm_core.make_sharp_splits(y, site, covariates, ...
    cfg.sharp_J, cfg.sharp_K, cfg.sharp_seed, ...
    cfg.sharp_max_half_attempts, cfg.sharp_max_inner_attempts);

if ~exist(cfg.output_dir, 'dir')
    mkdir(cfg.output_dir);
end

prepared_file = fullfile(cfg.output_dir, 'prepared_data.mat');
save(prepared_file, 'cfg', 'subject_ids', 'y', 'site', 'covariates', ...
    'roi_info', 'x_edges', 'geom', 'splits', 'sharp_splits', '-v7.3');

fprintf('Prepared %d subjects, %d ROIs, %d edges.\n', ...
    numel(y), geom.n_roi, geom.n_edges);
fprintf('Main splits: %d subjects x %d repetitions, retries=%d.\n', ...
    size(splits.fold, 1), size(splits.fold, 2), splits.total_retries);
fprintf('Split-half splits: %d repetitions.\n', cfg.sharp_J);
fprintf('Saved %s\n', prepared_file);

out = struct('prepared_file', prepared_file, ...
    'n_subjects', numel(y), 'n_roi', geom.n_roi, 'n_edges', geom.n_edges);
end
