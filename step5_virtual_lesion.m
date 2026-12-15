function out = step5_virtual_lesion(cfg)
%   STEP5_VIRTUAL_LESION  Split-half repeated virtual lesion analysis.
%
%   Function: remove all edges connected to each functional network in turn,
%   refit the complete and lesioned models on identical splits, and test the
%   AUC differences with the split-half repeated score test.
%
%   Required input file:
%     output/prepared_data.mat
%
%   Output files:
%     output/lesion_results.mat
%     output/lesion_summary.csv
%     output/lesion_fold_auc.csv

if nargin < 1
    cfg = config();
end

prepared = load(fullfile(cfg.output_dir, 'prepared_data.mat'));
y = prepared.y(:);
site = prepared.site(:);
subject_ids = prepared.subject_ids;
covariates = prepared.covariates;
x_edges = prepared.x_edges;
geom = prepared.geom;
roi_info = prepared.roi_info;
sharp_splits = prepared.sharp_splits;

J = cfg.sharp_J;
K = cfg.sharp_K;
p_fixed = cfg.p_threshold;

roi_networks = lower(strtrim(string(roi_info.network_names(:))));
networks = unique(roi_networks);
networks = networks(:);
n_net = numel(networks);
x_keep_all = cell(n_net, 1);
n_roi_net = zeros(n_net, 1);
n_removed = zeros(n_net, 1);
edge_removed = false(geom.n_edges, n_net);
for n = 1:n_net
    roi_in = roi_networks == networks(n);
    n_roi_net(n) = nnz(roi_in);
    touch = roi_in(geom.edge_i) | roi_in(geom.edge_j);
    edge_removed(:, n) = touch;
    n_removed(n) = nnz(touch);
    x_keep_all{n} = x_edges(~touch, :);
end

lcpm_core.ensure_pool(cfg);

outs = cell(J, 1);
parfor j = 1:J
    outs{j} = lcpm_core.sharp_models(j, sharp_splits.half{j}, x_edges, ...
        x_keep_all, y, site, covariates, p_fixed, K);
end

whole_auc = nan(J, 2, K);
lesion_auc = nan(J, n_net, 2, K);
D = nan(n_net, J, 2);
for j = 1:J
    o = outs{j};
    whole_auc(j, :, :) = reshape(o.whole_auc, 1, 2, K);
    lesion_auc(j, :, :, :) = reshape(o.lesion_auc, 1, n_net, 2, K);
    D(:, j, :) = reshape(o.D, n_net, 1, 2);
end

mean_whole = mean(whole_auc(:));
mean_delta = nan(n_net, 1);
mean_lesion = nan(n_net, 1);
sd_lesion = nan(n_net, 1);
z = nan(n_net, 1);
p = nan(n_net, 1);
ci_low = nan(n_net, 1);
ci_high = nan(n_net, 1);
for n = 1:n_net
    Dn = reshape(D(n, :, :), J, 2);
    mean_delta(n) = mean(Dn(:));
    mean_lesion(n) = mean(reshape(lesion_auc(:, n, :, :), [], 1));
    sd_lesion(n) = std(reshape(lesion_auc(:, n, :, :), [], 1));
    [z(n), p(n)] = lcpm_core.sharp_test(Dn);
    [ci_low(n), ci_high(n)] = lcpm_core.sharp_ci(Dn, 0.95);
end
q_fdr = lcpm_core.fdr(p);

fmt_headers = {'Network', 'N_ROI', 'N_RemovedEdges', 'Mean_Whole_AUC', ...
    'Mean_Lesion_AUC', 'SD_Lesion_AUC', 'Mean_Delta_AUC', ...
    'CI_Low', 'CI_High', 'z', 'p', 'q_FDR'};
fmt_cols = cell(1, numel(fmt_headers));
fmt_cols{1} = networks;
fmt_cols{2} = n_roi_net;
fmt_cols{3} = n_removed;
fmt_cols{4} = arrayfun(@(v) lcpm_core.sig3(v), ...
    repmat(mean_whole, n_net, 1), 'UniformOutput', false);
fmt_cols{5} = arrayfun(@(v) lcpm_core.sig3(v), mean_lesion, 'UniformOutput', false);
fmt_cols{6} = arrayfun(@(v) lcpm_core.sig3(v), sd_lesion, 'UniformOutput', false);
fmt_cols{7} = arrayfun(@(v) lcpm_core.sig3(v), mean_delta, 'UniformOutput', false);
fmt_cols{8} = arrayfun(@(v) lcpm_core.sig3(v), ci_low, 'UniformOutput', false);
fmt_cols{9} = arrayfun(@(v) lcpm_core.sig3(v), ci_high, 'UniformOutput', false);
fmt_cols{10} = arrayfun(@(v) lcpm_core.sig3(v), z, 'UniformOutput', false);
fmt_cols{11} = arrayfun(@(v) lcpm_core.sig3(v, 'p'), p, 'UniformOutput', false);
fmt_cols{12} = arrayfun(@(v) lcpm_core.sig3(v, 'q'), q_fdr, 'UniformOutput', false);
summary_file = fullfile(cfg.output_dir, 'lesion_summary.csv');
lcpm_core.write_csv(summary_file, fmt_headers, fmt_cols, ...
    repmat({''}, 1, numel(fmt_headers)));

n_rows = J * 2 * K * (1 + n_net);
row_J = nan(n_rows, 1);
row_h = nan(n_rows, 1);
row_k = nan(n_rows, 1);
row_model = strings(n_rows, 1);
row_net = strings(n_rows, 1);
row_auc = nan(n_rows, 1);
r = 0;
for j = 1:J
    for h = 1:2
        for k = 1:K
            r = r + 1;
            row_J(r) = j;
            row_h(r) = h;
            row_k(r) = k;
            row_model(r) = "whole";
            row_net(r) = "whole";
            row_auc(r) = whole_auc(j, h, k);
            for n = 1:n_net
                r = r + 1;
                row_J(r) = j;
                row_h(r) = h;
                row_k(r) = k;
                row_model(r) = "lesion";
                row_net(r) = networks(n);
                row_auc(r) = lesion_auc(j, n, h, k);
            end
        end
    end
end
fold_file = fullfile(cfg.output_dir, 'lesion_fold_auc.csv');
lcpm_core.write_csv(fold_file, ...
    {'J', 'Half', 'InnerFold', 'Model', 'Network', 'AUC'}, ...
    {row_J, row_h, row_k, row_model, row_net, row_auc}, ...
    {'%d', '%d', '%d', '', '', '%.17g'});

lesion_mat = fullfile(cfg.output_dir, 'lesion_results.mat');
save(lesion_mat, 'cfg', 'J', 'K', 'p_fixed', ...
    'whole_auc', 'lesion_auc', 'D', ...
    'mean_whole', 'mean_lesion', 'mean_delta', 'sd_lesion', ...
    'ci_low', 'ci_high', 'z', 'p', 'q_fdr', ...
    'networks', 'n_roi_net', 'n_removed', 'edge_removed', ...
    'geom', 'y', 'site', 'subject_ids', 'covariates', '-v7.3');

fprintf('Virtual lesion: complete AUC %.4f.\n', mean_whole);
for n = 1:n_net
    fprintf('  %-20s delta AUC %8.4f, 95%% CI [%.4f, %.4f], p = %.3g, q = %.3g\n', ...
        networks(n), mean_delta(n), ci_low(n), ci_high(n), p(n), q_fdr(n));
end
fprintf('Saved %s\n', lesion_mat);

out = struct('lesion_mat', lesion_mat, 'mean_whole', mean_whole, ...
    'mean_delta', mean_delta, 'z', z, 'p', p, 'q_fdr', q_fdr);
end
