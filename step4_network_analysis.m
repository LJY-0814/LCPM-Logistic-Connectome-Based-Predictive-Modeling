function out = step4_network_analysis(cfg)
%   STEP4_NETWORK_ANALYSIS  Stable edge and network description.
%
%   Function: count how often each edge is selected across all training folds
%   of the main analysis, keep the edges selected in every fold (100%
%   consistently selected), and summarize their node degrees and within- and
%   between-network counts.
%
%   Required input file:
%     output/prepared_data.mat
%
%   Output files:
%     output/stable_edges.csv
%     output/node_degree.csv
%     output/network_pairs.csv
%     output/high_degree_rois.csv
%     output/network_summary.csv
%     output/stable_networks.mat

if nargin < 1
    cfg = config();
end

prepared = load(fullfile(cfg.output_dir, 'prepared_data.mat'));
y = prepared.y(:);
site = prepared.site(:);
covariates = prepared.covariates;
x_edges = prepared.x_edges;
geom = prepared.geom;
roi_info = prepared.roi_info;
splits = prepared.splits;

R = cfg.n_iterations;
K = cfg.n_folds;
p_fixed = cfg.p_threshold;

lcpm_core.ensure_pool(cfg);

outs = cell(R, 1);
parfor rep = 1:R
    outs{rep} = lcpm_core.count_selection(rep, x_edges, y, site, ...
        covariates, splits.fold, p_fixed, cfg);
end

n_edges = geom.n_edges;
sel_pos = zeros(n_edges, 1);
sel_neg = zeros(n_edges, 1);
for rep = 1:R
    sel_pos = sel_pos + outs{rep}.sel_pos;
    sel_neg = sel_neg + outs{rep}.sel_neg;
end

n_selection_folds = R * K;
freq_threshold = cfg.stable_fraction;
required_count = ceil(freq_threshold * n_selection_folds);
stable_pos = sel_pos >= required_count;
stable_neg = sel_neg >= required_count;
n_pos = nnz(stable_pos);
n_neg = nnz(stable_neg);
n_total = n_pos + n_neg;

roi_numbers = roi_info.roi_numbers(:);
roi_regions = roi_info.region_names(:);
roi_networks = lower(strtrim(string(roi_info.network_names(:))));
networks = unique(roi_networks);
networks = networks(:);
expected_networks = ["cingulo-opercular"; "default"; "fronto-parietal"; ...
    "occipital"; "sensorimotor"];
assert(isequal(networks, expected_networks));
abbrev = ["CON"; "DMN"; "FPN"; "OCC"; "SMN"];
display_names = ["cingulo-opercular network"; "default mode network"; ...
    "fronto-parietal network"; "occipital network"; ...
    "sensorimotor network"];
n_net = numel(networks);
[~, net_code] = ismember(roi_networks, networks);
net_code = net_code(:);

Mpos = zeros(n_net);
Mneg = zeros(n_net);
for e = 1:n_edges
    a = net_code(geom.edge_i(e));
    b = net_code(geom.edge_j(e));
    if stable_pos(e)
        Mpos(a, b) = Mpos(a, b) + 1;
        if a ~= b
            Mpos(b, a) = Mpos(b, a) + 1;
        end
    end
    if stable_neg(e)
        Mneg(a, b) = Mneg(a, b) + 1;
        if a ~= b
            Mneg(b, a) = Mneg(b, a) + 1;
        end
    end
end

n_roi = geom.n_roi;
deg_pos = accumarray([geom.edge_i(stable_pos); geom.edge_j(stable_pos)], ...
    1, [n_roi, 1]);
deg_neg = accumarray([geom.edge_i(stable_neg); geom.edge_j(stable_neg)], ...
    1, [n_roi, 1]);
deg_total = deg_pos + deg_neg;

rows = cell(n_net * (n_net + 1) / 2, 6);
q = 0;
for r = 1:n_net
    for c = 1:r
        q = q + 1;
        if r == c
            kind = "within";
        else
            kind = "between";
        end
        rows(q, :) = {abbrev(r), abbrev(c), kind, ...
            Mpos(r, c), Mneg(r, c), Mpos(r, c) + Mneg(r, c)};
    end
end
pair_table = cell2table(rows, 'VariableNames', ...
    {'Network1', 'Network2', 'Type', 'Positive_edges', ...
     'Negative_edges', 'Total_edges'});
pair_file = fullfile(cfg.output_dir, 'network_pairs.csv');
writetable(pair_table, pair_file);

functional_network = reshape(display_names(net_code), [], 1);
degree_table = table(roi_numbers, roi_regions, functional_network, ...
    deg_pos, deg_neg, deg_total, 'VariableNames', ...
    {'ROI_ID', 'Region', 'Functional_network', ...
     'Positive_degree', 'Negative_degree', 'Total_degree'});
degree_file = fullfile(cfg.output_dir, 'node_degree.csv');
writetable(degree_table, degree_file);

idx = [find(stable_pos); find(stable_neg)];
direction = [repmat("Positive", n_pos, 1); repmat("Negative", n_neg, 1)];
edge_table = table(idx, ...
    roi_numbers(geom.edge_i(idx)), ...
    roi_regions(geom.edge_i(idx)), ...
    roi_networks(geom.edge_i(idx)), ...
    roi_numbers(geom.edge_j(idx)), ...
    roi_regions(geom.edge_j(idx)), ...
    roi_networks(geom.edge_j(idx)), ...
    direction, ...
    sel_pos(idx), sel_neg(idx), ...
    repmat(n_selection_folds, n_total, 1), ...
    repmat("TRUE", n_total, 1), ...
    zeros(n_total, 1), ...
    'VariableNames', ...
    {'Edge_ID', 'ROI1_ID', 'ROI1_Region', 'ROI1_Network', ...
     'ROI2_ID', 'ROI2_Region', 'ROI2_Network', 'Stable_direction', ...
     'Positive_selection_count', 'Negative_selection_count', ...
     'Total_folds', 'Selected_in_10000_folds', 'Sign_flips'});
edge_file = fullfile(cfg.output_dir, 'stable_edges.csv');
writetable(edge_table, edge_file);

sign_name = strings(0, 1);
roi_id = zeros(0, 1);
region = strings(0, 1);
hem = strings(0, 1);
network = strings(0, 1);
degree = zeros(0, 1);
x = zeros(0, 1);
y_mni = zeros(0, 1);
z = zeros(0, 1);
for s = 1:2
    if s == 1
        candidates = find(deg_pos > cfg.high_degree_threshold);
        sign_label = "Positive";
    else
        candidates = find(deg_neg > cfg.high_degree_threshold);
        sign_label = "Negative";
    end
    for j = 1:numel(candidates)
        r = candidates(j);
        sign_name(end + 1, 1) = sign_label;
        roi_id(end + 1, 1) = roi_numbers(r);
        if roi_info.x(r) > 0
            h = "R";
            prefix = "Right ";
        elseif roi_info.x(r) < 0
            h = "L";
            prefix = "Left ";
        else
            h = "Midline";
            prefix = "";
        end
        region(end + 1, 1) = prefix + roi_regions(r);
        hem(end + 1, 1) = h;
        network(end + 1, 1) = display_names(net_code(r));
        if s == 1
            degree(end + 1, 1) = deg_pos(r);
        else
            degree(end + 1, 1) = deg_neg(r);
        end
        x(end + 1, 1) = roi_info.x(r);
        y_mni(end + 1, 1) = roi_info.y(r);
        z(end + 1, 1) = roi_info.z(r);
    end
end
high_table = table(sign_name, roi_id, region, hem, network, degree, ...
    x, y_mni, z, 'VariableNames', ...
    {'Stable_network', 'ROI_ID', 'Region', 'Hemisphere', ...
     'Functional_network', 'Degree', 'MNI_x', 'MNI_y', 'MNI_z'});
high_file = fullfile(cfg.output_dir, 'high_degree_rois.csv');
writetable(high_table, high_file);

sign_labels = ["positive"; "negative"; "total"];
edge_counts = [n_pos; n_neg; n_total];
within_counts = [sum(diag(Mpos)); sum(diag(Mneg)); ...
    sum(diag(Mpos)) + sum(diag(Mneg))];
between_counts = edge_counts - within_counts;
nonzero_roi = [nnz(deg_pos); nnz(deg_neg); nnz(deg_total)];
max_degree = [max(deg_pos); max(deg_neg); max(deg_total)];
mean_degree = [mean(deg_pos); mean(deg_neg); mean(deg_total)];
top_roi = strings(3, 1);
top_degree = zeros(3, 1);
for i = 1:3
    if i == 1
        d = deg_pos;
    elseif i == 2
        d = deg_neg;
    else
        d = deg_total;
    end
    [top_degree(i), r] = max(d);
    top_roi(i) = sprintf('%s (ROI%d)', roi_regions(r), roi_numbers(r));
end
summary_table = table(sign_labels, edge_counts, within_counts, ...
    between_counts, nonzero_roi, max_degree, mean_degree, ...
    top_roi, top_degree, 'VariableNames', ...
    {'Stable_network', 'Stable_edges', 'Within_edges', 'Between_edges', ...
     'Nonzero_ROI', 'Max_degree', 'Mean_degree', 'Top_ROI', 'Top_ROI_degree'});
summary_file = fullfile(cfg.output_dir, 'network_summary.csv');
writetable(summary_table, summary_file);

mat_file = fullfile(cfg.output_dir, 'stable_networks.mat');
save(mat_file, 'stable_pos', 'stable_neg', 'Mpos', 'Mneg', ...
    'deg_pos', 'deg_neg', 'deg_total', ...
    'pair_table', 'degree_table', 'edge_table', 'high_table', ...
    'summary_table', 'freq_threshold', 'required_count', ...
    'n_selection_folds', '-v7.3');

fprintf('Stable edges: %d positive, %d negative, %d total.\n', ...
    n_pos, n_neg, n_total);
fprintf('Within-network edges: %d positive, %d negative.\n', ...
    sum(diag(Mpos)), sum(diag(Mneg)));
fprintf('Saved %s\n', mat_file);

out = struct('mat_file', mat_file, 'pair_file', pair_file, ...
    'degree_file', degree_file, 'edge_file', edge_file, ...
    'high_file', high_file, 'summary_file', summary_file, ...
    'n_pos', n_pos, 'n_neg', n_neg, 'n_total', n_total);
end
