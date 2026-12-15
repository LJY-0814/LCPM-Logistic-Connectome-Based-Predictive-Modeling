function out = step3_permutation_test(cfg)
%   STEP3_PERMUTATION_TEST  Label-permutation test of the main analysis.
%
%   Function: run 1,000 label permutations, each with label-stratified
%   10-fold cross-validation, and compare the resulting AUC values
%   with the observed mean out-of-fold AUC of the main analysis.
%
%   Required input files:
%     output/prepared_data.mat
%     output/main_results.mat
%
%   Output files:
%     output/permutation_results.mat
%     output/permutation_summary.csv
%     output/permutation_per_permutation.csv

if nargin < 1
    cfg = config();
end

prepared = load(fullfile(cfg.output_dir, 'prepared_data.mat'));
main = load(fullfile(cfg.output_dir, 'main_results.mat'));

y = prepared.y(:);
site = prepared.site(:);
covariates = prepared.covariates;
x_edges = prepared.x_edges;
geom = prepared.geom;

R = cfg.n_permutations;
K = cfg.n_folds;
p_fixed = cfg.p_threshold;
T_obs = main.mean_auc;

lcpm_core.ensure_pool(cfg);

outs = cell(R, 1);
parfor b = 1:R
    rng(cfg.seed + 1000 + b, 'twister');
    y_perm = y(randperm(numel(y)));
    [fold, info] = lcpm_core.make_one_fold(y_perm, site, covariates, ...
        K, cfg.seed + 200000 + b, cfg.perm_split_max_attempts);
    o = struct();
    o.y_perm = y_perm;
    o.fold = fold;
    o.attempts = info.attempts;
    o.ok = info.ok;
    o.auc = NaN;
    o.oof = nan(numel(y), 1);
    if info.ok
        try
            r = lcpm_core.rep_cv(1, x_edges, y_perm, site, covariates, ...
                fold, p_fixed, cfg);
            o.auc = r.auc;
            o.oof = r.oof;
        catch
            o.ok = false;
        end
    end
    outs{b} = o;
end

perm_auc = nan(R, 1);
perm_oof = nan(numel(y), R);
perm_valid = false(R, 1);
perm_attempts = nan(R, 1);
for b = 1:R
    o = outs{b};
    perm_auc(b) = o.auc;
    perm_oof(:, b) = o.oof;
    perm_valid(b) = isfinite(o.auc);
    perm_attempts(b) = o.attempts;
end

n_valid = nnz(perm_valid);
exceed = nnz(perm_auc >= T_obs);
perm_p = (1 + exceed) / (R + 1);
null_mean = mean(perm_auc(perm_valid));
null_sd = std(perm_auc(perm_valid));
perm_exceed = exceed;
perm_n_valid = n_valid;
perm_null_mean = null_mean;
perm_null_sd = null_sd;

per_perm_file = fullfile(cfg.output_dir, 'permutation_per_permutation.csv');
lcpm_core.write_csv(per_perm_file, ...
    {'Permutation', 'AUC', 'Valid', 'Attempts'}, ...
    {(1:R).', perm_auc, double(perm_valid), perm_attempts}, ...
    {'%d', '%.17g', '%d', '%d'});

summary_file = fullfile(cfg.output_dir, 'permutation_summary.csv');
summary_rows = {
    'Method', 'Permutation scheme', ...
        'one label shuffle and one 10-fold CV per permutation';
    'Method', 'Observed statistic', 'main analysis mean out-of-fold AUC';
    'Method', 'N permutations', sprintf('%d', R);
    'Result', 'T_obs', lcpm_core.sig3(T_obs);
    'Result', 'Null mean', lcpm_core.sig3(null_mean);
    'Result', 'Null SD', lcpm_core.sig3(null_sd);
    'Result', 'Exceedance', sprintf('%d', exceed);
    'Result', 'N valid', sprintf('%d', n_valid);
    'Result', 'One-sided p', lcpm_core.sig3(perm_p, 'p')
    };
lcpm_core.write_csv(summary_file, {'Section', 'Metric', 'Value'}, ...
    {summary_rows(:, 1), summary_rows(:, 2), summary_rows(:, 3)}, ...
    {'', '', ''});

perm_mat = fullfile(cfg.output_dir, 'permutation_results.mat');
save(perm_mat, 'cfg', 'R', 'K', 'p_fixed', 'T_obs', ...
    'perm_auc', 'perm_oof', 'perm_valid', 'perm_attempts', ...
    'perm_exceed', 'perm_n_valid', 'perm_p', ...
    'perm_null_mean', 'perm_null_sd', ...
    'y', 'site', 'covariates', 'geom', '-v7.3');

fprintf('Permutation test: %d/%d valid, exceedance %d, p = %.4g.\n', ...
    n_valid, R, exceed, perm_p);
fprintf('Saved %s\n', perm_mat);

out = struct('perm_mat', perm_mat, 'T_obs', T_obs, ...
    'null_mean', null_mean, 'null_sd', null_sd, ...
    'exceed', exceed, 'n_valid', n_valid, 'perm_p', perm_p);
end
