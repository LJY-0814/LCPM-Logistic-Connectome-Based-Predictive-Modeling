function out = step2_main_analysis(cfg)
%   STEP2_MAIN_ANALYSIS  Main repeated cross-validated LCPM analysis.
%
%   Function: run the label-stratified 10-fold cross-validation repeated
%   1,000 times with the fixed residualized edge model, and report AUC plus
%   accuracy, sensitivity, specificity and balanced accuracy at threshold 0.50.
%
%   Required input file:
%     output/prepared_data.mat
%
%   Output files:
%     output/main_results.mat
%     output/main_summary.csv
%     output/main_per_repetition.csv

if nargin < 1
    cfg = config();
end

prepared = load(fullfile(cfg.output_dir, 'prepared_data.mat'));
y = prepared.y(:);
site = prepared.site(:);
covariates = prepared.covariates;
subject_ids = prepared.subject_ids;
x_edges = prepared.x_edges;
geom = prepared.geom;
splits = prepared.splits;

R = cfg.n_iterations;
K = cfg.n_folds;
p_fixed = cfg.p_threshold;
thr = cfg.class_threshold;

lcpm_core.ensure_pool(cfg);

outs = cell(R, 1);
parfor rep = 1:R
    outs{rep} = lcpm_core.rep_cv(rep, x_edges, y, site, covariates, ...
        splits.fold, p_fixed, cfg);
end

oof = nan(numel(y), R);
auc = nan(R, 1);
n_pos = nan(R, K);
n_neg = nan(R, K);
for rep = 1:R
    o = outs{rep};
    oof(:, rep) = o.oof;
    auc(rep) = o.auc;
    n_pos(rep, :) = o.n_pos.';
    n_neg(rep, :) = o.n_neg.';
end

met = cell(R, 1);
for rep = 1:R
    met{rep} = lcpm_core.metrics(y, oof(:, rep), thr);
end
M = [met{:}];
acc = [M.accuracy].';
sen = [M.sensitivity].';
spe = [M.specificity].';
bal = [M.balanced_accuracy].';
tp = [M.tp].';
fp = [M.fp].';
tn = [M.tn].';
fn = [M.fn].';

mean_auc = mean(auc);
sd_auc = std(auc);
median_auc = median(auc);
min_auc = min(auc);
max_auc = max(auc);

acc_mean = mean(acc);
acc_sd = std(acc);
sen_mean = mean(sen);
sen_sd = std(sen);
spe_mean = mean(spe);
spe_sd = std(spe);
bal_mean = mean(bal);
bal_sd = std(bal);

pool_tp = sum(tp);
pool_fp = sum(fp);
pool_tn = sum(tn);
pool_fn = sum(fn);
pool_acc = (pool_tp + pool_tn) / (pool_tp + pool_tn + pool_fp + pool_fn);
pool_sen = pool_tp / (pool_tp + pool_fn);
pool_spe = pool_tn / (pool_tn + pool_fp);
pool_bal = (pool_sen + pool_spe) / 2;

per_rep_file = fullfile(cfg.output_dir, 'main_per_repetition.csv');
lcpm_core.write_csv(per_rep_file, ...
    {'Repetition', 'AUC', 'Accuracy', 'Sensitivity', 'Specificity', ...
     'BalancedAccuracy', 'TP', 'FP', 'TN', 'FN'}, ...
    {(1:R).', auc, acc, sen, spe, bal, tp, fp, tn, fn}, ...
    {'%d', '%.17g', '%.17g', '%.17g', '%.17g', '%.17g', ...
     '%d', '%d', '%d', '%d'});

summary_file = fullfile(cfg.output_dir, 'main_summary.csv');
summary_rows = {
    'Sample', 'N subjects', sprintf('%d', numel(y));
    'Sample', 'N sites', sprintf('%d', numel(unique(site)));
    'Sample', 'SR / NSI', sprintf('%d / %d', nnz(y == 1), nnz(y == 0));
    'Sample', 'ROIs / edges', sprintf('%d / %d', geom.n_roi, geom.n_edges);
    'Design', 'Repeated 10-fold CV', sprintf('%d x %d', R, K);
    'Design', 'Stratification', 'label only';
    'Design', 'p threshold', sprintf('%.1f', p_fixed);
    'Design', 'Classification threshold', sprintf('%.2f', thr);
    'AUC', 'Mean OOF AUC', lcpm_core.sig3(mean_auc);
    'AUC', 'SD OOF AUC', lcpm_core.sig3(sd_auc);
    'AUC', 'Median OOF AUC', lcpm_core.sig3(median_auc);
    'AUC', 'Min OOF AUC', lcpm_core.sig3(min_auc);
    'AUC', 'Max OOF AUC', lcpm_core.sig3(max_auc);
    'Threshold 0.50', 'Accuracy mean', lcpm_core.sig3(acc_mean);
    'Threshold 0.50', 'Accuracy SD', lcpm_core.sig3(acc_sd);
    'Threshold 0.50', 'Sensitivity mean', lcpm_core.sig3(sen_mean);
    'Threshold 0.50', 'Sensitivity SD', lcpm_core.sig3(sen_sd);
    'Threshold 0.50', 'Specificity mean', lcpm_core.sig3(spe_mean);
    'Threshold 0.50', 'Specificity SD', lcpm_core.sig3(spe_sd);
    'Threshold 0.50', 'Balanced accuracy mean', lcpm_core.sig3(bal_mean);
    'Threshold 0.50', 'Balanced accuracy SD', lcpm_core.sig3(bal_sd);
    'Threshold 0.50', 'Pooled TP / FP / TN / FN', ...
        sprintf('%d / %d / %d / %d', pool_tp, pool_fp, pool_tn, pool_fn)
    };
lcpm_core.write_csv(summary_file, {'Section', 'Metric', 'Value'}, ...
    {summary_rows(:, 1), summary_rows(:, 2), summary_rows(:, 3)}, ...
    {'', '', ''});

main_mat = fullfile(cfg.output_dir, 'main_results.mat');
save(main_mat, 'cfg', 'R', 'K', 'p_fixed', 'thr', ...
    'y', 'site', 'subject_ids', 'covariates', 'geom', ...
    'oof', 'auc', 'n_pos', 'n_neg', ...
    'acc', 'sen', 'spe', 'bal', 'tp', 'fp', 'tn', 'fn', ...
    'mean_auc', 'sd_auc', 'median_auc', 'min_auc', 'max_auc', ...
    'acc_mean', 'acc_sd', 'sen_mean', 'sen_sd', ...
    'spe_mean', 'spe_sd', 'bal_mean', 'bal_sd', ...
    'pool_tp', 'pool_fp', 'pool_tn', 'pool_fn', ...
    'pool_acc', 'pool_sen', 'pool_spe', 'pool_bal', '-v7.3');

fprintf('Main analysis: mean AUC %.4f (SD %.4f).\n', mean_auc, sd_auc);
fprintf('Threshold 0.50: accuracy %.3f, sensitivity %.3f, specificity %.3f.\n', ...
    acc_mean, sen_mean, spe_mean);
fprintf('Saved %s\n', main_mat);

out = struct('main_mat', main_mat, ...
    'mean_auc', mean_auc, 'sd_auc', sd_auc, ...
    'acc_mean', acc_mean, 'sen_mean', sen_mean, 'spe_mean', spe_mean, ...
    'bal_mean', bal_mean);
end
