classdef lcpm_core
%   LCPM_CORE Shared routines of the LCPM pipeline.
%
%   Function: data loading, edge preparation, residualized model fitting,
%   performance metrics, and SHARP inference used by the step scripts.
%
%   Required input files: none; all inputs are passed as arguments.

    methods (Static)

        function [conn, y, covariates, roi_info, subject_ids, site] = load_data(cfg)
            roi_table = readtable(cfg.roi_table_file, 'VariableNamingRule', 'preserve');
            if width(roi_table) < 8
                error(['ROI table %s must have at least 8 columns: column 1 = ROI column ', ...
                       'indices, column 2 = region names, column 8 = network names.'], ...
                    cfg.roi_table_file);
            end

            roi_numbers = roi_table{:, 1};
            if ~isnumeric(roi_numbers)
                error('ROI table %s: column 1 (ROI column indices) must be numeric.', ...
                    cfg.roi_table_file);
            end
            roi_numbers = double(roi_numbers(:));
            if any(~isfinite(roi_numbers)) || any(roi_numbers < 1) ...
                    || any(roi_numbers ~= round(roi_numbers))
                error('ROI table %s: column 1 must contain positive integer column indices.', ...
                    cfg.roi_table_file);
            end
            if numel(unique(roi_numbers)) ~= numel(roi_numbers)
                error('ROI table %s: column 1 contains duplicate ROI indices.', ...
                    cfg.roi_table_file);
            end

            region_names = string(roi_table{:, 2});
            network_names = lower(strtrim(string(roi_table{:, 8})));
            bad_network = ismissing(network_names) | network_names == "";
            if any(bad_network)
                error(['ROI table %s: column 8 (network) is empty for %d ROI(s) (table row(s) %s). ', ...
                       'Every ROI needs a network label for the lesion analysis.'], ...
                    cfg.roi_table_file, nnz(bad_network), mat2str(find(bad_network).'));
            end

            n_roi = numel(roi_numbers);
            if n_roi < 3
                error('ROI table %s defines %d ROIs; at least 3 are required.', ...
                    cfg.roi_table_file, n_roi);
            end
            roi_x = double(roi_table{:, 3});
            roi_y = double(roi_table{:, 4});
            roi_z = double(roi_table{:, 5});

            files = dir(fullfile(cfg.data_dir, '*.mat'));
            if isempty(files)
                error('No .mat files found in %s.', cfg.data_dir);
            end

            n_found = numel(files);
            file_nums = nan(n_found, 3);
            file_ids = strings(n_found, 1);
            keep = false(n_found, 1);
            for k = 1:n_found
                tok = regexp(files(k).name, '^ROISignals_S(\d+)-(\d+)-(\d+)\.mat$', ...
                    'tokens', 'once');
                if isempty(tok)
                    continue
                end
                file_nums(k, :) = str2double(tok);
                file_ids(k) = "S" + strjoin(string(tok), "-");
                keep(k) = true;
            end
            files = files(keep);
            file_nums = file_nums(keep, :);
            file_ids = file_ids(keep);
            if isempty(files)
                error(['No file in %s matches the expected name pattern ', ...
                       'ROISignals_S<site>-<session>-<id>.mat.'], cfg.data_dir);
            end
            if numel(unique(file_ids)) ~= numel(file_ids)
                error('Duplicate subject ids in %s: two files share the same id.', cfg.data_dir);
            end

            [~, order] = sortrows(file_nums, [1 2 3]);
            files = files(order);
            file_ids = file_ids(order);
            file_nums = file_nums(order, :);
            n_subjects = numel(files);
            subject_ids = file_ids;
            site = file_nums(:, 1);

            label_table = readtable(cfg.label_file, 'ReadVariableNames', false);
            if height(label_table) ~= n_subjects
                error('Label file %s has %d rows but %d subject files were found.', ...
                    cfg.label_file, height(label_table), n_subjects);
            end

            if isempty(cfg.subject_id_column)
                warning('LCPM:rowOrderLabels', ...
                    ['cfg.subject_id_column is empty: label rows are matched to subjects by ', ...
                     'row order, which cannot be verified.']);
            else
                col = cfg.subject_id_column;
                if col < 1 || col > width(label_table)
                    error('cfg.subject_id_column = %d but %s has %d columns.', ...
                        col, cfg.label_file, width(label_table));
                end
                raw_ids = label_table{:, col};
                if isnumeric(raw_ids)
                    error(['cfg.subject_id_column = %d is numeric, so the label rows cannot be ', ...
                           'matched to the ids in the file names. Point cfg.subject_id_column at ', ...
                           'the id column, or set it to [] to use row order.'], col);
                end
                label_ids = strtrim(string(raw_ids));
                if numel(unique(label_ids)) ~= n_subjects || ~all(ismember(file_ids, label_ids))
                    missing_ids = setdiff(file_ids, label_ids);
                    extra_ids = setdiff(label_ids, file_ids);
                    missing_msg = 'none';
                    extra_msg = 'none';
                    if ~isempty(missing_ids)
                        missing_msg = strjoin(missing_ids(1:min(3, numel(missing_ids))).', ', ');
                    end
                    if ~isempty(extra_ids)
                        extra_msg = strjoin(extra_ids(1:min(3, numel(extra_ids))).', ', ');
                    end
                    error(['The subject ids in column %d of %s do not match the %d connectivity ', ...
                           'files. %d file id(s) are missing from the table (e.g. %s); the table ', ...
                           'has %d id(s) without a file (e.g. %s).'], ...
                        col, cfg.label_file, n_subjects, numel(missing_ids), missing_msg, ...
                        numel(extra_ids), extra_msg);
                end
                [~, loc] = ismember(file_ids, label_ids);
                label_table = label_table(loc, :);
            end

            needed = [cfg.label_column, cfg.covariate_columns];
            if max(needed) > width(label_table) || min(needed) < 1
                error('Label file %s has %d columns, but config.m refers to columns %s.', ...
                    cfg.label_file, width(label_table), mat2str(needed));
            end

            y_raw = label_table{:, cfg.label_column};
            if ~isnumeric(y_raw)
                error('Label file %s: column %d (label) must be numeric.', ...
                    cfg.label_file, cfg.label_column);
            end
            y = double(y_raw(:));

            if isempty(cfg.covariate_columns)
                covariates = zeros(n_subjects, 0);
            else
                covariates = label_table{:, cfg.covariate_columns};
                if ~isnumeric(covariates)
                    error('Label file %s: columns %s (covariates) must all be numeric.', ...
                        cfg.label_file, mat2str(cfg.covariate_columns));
                end
                covariates = double(covariates);
            end

            n_cols = max(roi_numbers);
            conn = zeros(n_roi, n_roi, n_subjects);
            for k = 1:n_subjects
                S = load(fullfile(cfg.data_dir, files(k).name), 'ROISignals');
                if ~isfield(S, 'ROISignals')
                    error('File %s does not contain a ROISignals variable.', files(k).name);
                end
                if size(S.ROISignals, 2) < n_cols
                    error(['File %s has %d columns but the ROI table refers to column %d. ', ...
                           'Is this ROI table the right one for this dataset?'], ...
                        files(k).name, size(S.ROISignals, 2), n_cols);
                end
                conn(:, :, k) = corrcoef(S.ROISignals(:, roi_numbers));
            end

            roi_info = struct( ...
                'roi_numbers', roi_numbers, ...
                'region_names', region_names, ...
                'network_names', network_names, ...
                'x', roi_x, ...
                'y', roi_y, ...
                'z', roi_z);

            fprintf(['Loaded %d subjects (%d with label 1, %d with label 0), %d ROIs, ', ...
                     '%d covariates.\n'], ...
                n_subjects, nnz(y == 1), nnz(y == 0), n_roi, size(covariates, 2));
        end

        function [x_edges, geom] = prepare_edges(conn)
            if ~isnumeric(conn) || ndims(conn) ~= 3 || size(conn, 1) ~= size(conn, 2)
                error('conn must be a 3-D square numeric array (ROI x ROI x subjects).');
            end
            n_roi = size(conn, 1);
            n_subjects = size(conn, 3);
            if n_roi < 3
                error('At least 3 ROIs are required; got %d.', n_roi);
            end

            upper = triu(true(n_roi), 1);
            edge_lin = find(upper);
            [edge_i, edge_j] = ind2sub([n_roi, n_roi], edge_lin);
            n_edges_full = numel(edge_lin);

            x_edges = zeros(n_edges_full, n_subjects);
            for s = 1:n_subjects
                m = conn(:, :, s);
                x_edges(:, s) = atanh(m(edge_lin));
            end

            bad_edge = any(~isfinite(x_edges), 2);
            n_dropped = nnz(bad_edge);
            if n_dropped > 0
                warning('LCPM:nonFiniteEdges', ...
                    ['%d of %d edges have a non-finite Fisher z (r = +-1 or a constant ROI ', ...
                     'time series) and were removed; %d edges remain.'], ...
                    n_dropped, n_edges_full, n_edges_full - n_dropped);
            end

            x_edges = x_edges(~bad_edge, :);
            geom = struct( ...
                'n_roi', n_roi, ...
                'n_edges', n_edges_full - n_dropped, ...
                'edge_i', edge_i(~bad_edge), ...
                'edge_j', edge_j(~bad_edge), ...
                'n_dropped_edges', n_dropped, ...
                'dropped_pairs', [edge_i(bad_edge), edge_j(bad_edge)]);
        end

        function auc = auc(labels, scores)
            labels = labels(:);
            scores = scores(:);
            if ~isnumeric(labels) || ~isnumeric(scores)
                error('labels and scores must be numeric.');
            end
            if numel(labels) ~= numel(scores)
                error('labels and scores must have the same number of elements (%d vs %d).', ...
                    numel(labels), numel(scores));
            end
            if any(~isfinite(scores))
                error('scores must be finite (found %d non-finite value(s)).', ...
                    nnz(~isfinite(scores)));
            end

            is_pos = labels == 1;
            n_pos = nnz(is_pos);
            n_neg = numel(labels) - n_pos;
            if n_pos == 0 || n_neg == 0
                auc = NaN;
                return
            end

            ranks = average_ranks(scores);
            auc = (sum(ranks(is_pos)) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg);
        end

        function m = metrics(y, prob, thr)
            y = y(:);
            prob = prob(:);
            if numel(y) ~= numel(prob)
                error('y and prob must have the same length.');
            end
            if any(~isfinite(prob))
                error('prob contains non-finite values.');
            end

            pred = prob >= thr;
            tp = nnz(pred & y == 1);
            fn = nnz(~pred & y == 1);
            fp = nnz(pred & y == 0);
            tn = nnz(~pred & y == 0);

            m = struct();
            m.threshold = thr;
            m.tp = tp;
            m.fn = fn;
            m.fp = fp;
            m.tn = tn;
            m.n = numel(y);
            m.n_pos = nnz(y == 1);
            m.n_neg = nnz(y == 0);
            m.accuracy = (tp + tn) / m.n;
            m.sensitivity = tp / max(tp + fn, 1);
            m.specificity = tn / max(tn + fp, 1);
            m.balanced_accuracy = (m.sensitivity + m.specificity) / 2;
            m.precision = tp / max(tp + fp, 1);
            m.confusion = [tp, fn; fp, tn];
        end

        function s = sig3(x, kind)
            if nargin < 2 || isempty(kind)
                kind = '';
            end
            if ~isfinite(x)
                s = 'NA';
                return
            end
            if any(strcmpi(kind, {'p', 'q'})) && x < 0.001
                s = '<0.001';
                return
            end
            if x == round(x) && abs(x) < 1e15
                s = sprintf('%d', x);
                return
            end
            ax = abs(x);
            if ax < 1e-4
                s = sprintf('%.3g', x);
                return
            end
            e = floor(log10(ax));
            decimals = 2 - e;
            if decimals < 0
                scale = 10 ^ (-decimals);
                y = round(x / scale) * scale;
                s = sprintf('%.0f', y);
            else
                s = sprintf('%.*f', decimals, x);
            end
        end

        function write_csv(path, headers, cols, formats)
            headers = cellstr(string(headers));
            n_col = numel(headers);
            if numel(cols) ~= n_col
                error('headers/cols length mismatch.');
            end
            if nargin < 4 || isempty(formats)
                formats = repmat({''}, 1, n_col);
            end
            n_row = numel(cols{1});
            for j = 1:n_col
                if numel(cols{j}) ~= n_row
                    error('Column %d has %d rows, expected %d.', j, numel(cols{j}), n_row);
                end
            end
            fid = fopen(path, 'w');
            if fid < 0
                error('Cannot open %s for writing.', path);
            end
            cleanup = onCleanup(@() fclose(fid));
            fprintf(fid, '%s\n', strjoin(headers, ','));
            for i = 1:n_row
                parts = cell(1, n_col);
                for j = 1:n_col
                    v = cols{j};
                    if isnumeric(v)
                        x = v(i);
                        if ~isfinite(x)
                            parts{j} = 'NA';
                        elseif isempty(formats{j})
                            parts{j} = sprintf('%.15g', x);
                        else
                            parts{j} = sprintf(formats{j}, x);
                        end
                    else
                        s = string(v);
                        s = s(i);
                        if ismissing(s)
                            parts{j} = '';
                        else
                            s = char(s);
                            if contains(s, ',') || contains(s, '"') || contains(s, newline)
                                s = ['"', strrep(s, '"', '""'), '"'];
                            end
                            parts{j} = s;
                        end
                    end
                end
                fprintf(fid, '%s\n', strjoin(parts, ','));
            end
        end

        function q = fdr(p)
            p = p(:);
            q = nan(size(p));
            ok = ~isnan(p);
            if ~any(ok)
                return
            end
            p_ok = p(ok);
            m = numel(p_ok);
            [~, order] = sort(p_ok);
            ranks = (1:m).';
            q_sorted = p_ok(order) .* m ./ ranks;
            q_sorted = flipud(cummin(flipud(q_sorted)));
            q_sorted = min(q_sorted, 1);
            q_ok = nan(m, 1);
            q_ok(order) = q_sorted;
            q(ok) = q_ok;
        end

        function fit = resid_fit(D, y, site, C)
            D = double(D);
            y = y(:);
            site = site(:);
            C = double(C);
            n = size(D, 2);
            n_edges = size(D, 1);
            if numel(y) ~= n || numel(site) ~= n || size(C, 1) ~= n
                error('D/y/site/C subject dimensions do not match.');
            end
            if size(C, 2) ~= 4
                error('C must have exactly 4 covariates [HAMD17, sex, age, education].');
            end
            if any(~isfinite(D(:))) || any(~isfinite(y)) || any(~isfinite(C(:)))
                error('D/y/C contain non-finite values.');
            end
            if any(~(y == 0 | y == 1))
                error('y must be 0/1.');
            end

            mu = mean(C, 1);
            Cc = C - mu;
            site_levels = unique(site);
            n_sites = numel(site_levels);
            if n_sites < 2
                error('At least 2 sites are required.');
            end
            [~, site_idx] = ismember(site, site_levels);
            ref = n_sites;

            X = zeros(n, 2 + (n_sites - 1) + 4);
            X(:, 1) = 1;
            X(:, 2) = y;
            for s = 1:(n_sites - 1)
                X(:, 2 + s) = double(site_idx == s) - double(site_idx == ref);
            end
            X(:, (2 + n_sites - 1) + (1:4)) = Cc;
            if rank(X) < size(X, 2)
                error('Site+covariate design is rank deficient (%d columns, rank %d).', ...
                    size(X, 2), rank(X));
            end

            B = X \ D.';
            if any(~isfinite(B(:)))
                error('Site+covariate OLS produced non-finite coefficients.');
            end
            alpha = B(1, :);
            beta_y = B(2, :);
            gamma_nonref = B(3:(2 + n_sites - 1), :);
            gamma_ref = -sum(gamma_nonref, 1);
            gamma = [gamma_nonref; gamma_ref];
            delta = B((2 + n_sites):end, :);
            if size(delta, 1) ~= 4
                error('Internal error: delta has %d rows, expected 4.', size(delta, 1));
            end
            if max(abs(sum(gamma, 1))) > 1e-9
                error('Sum-to-zero gamma failed (max |sum gamma| %.3g).', ...
                    max(abs(sum(gamma, 1))));
            end

            fit = struct();
            fit.site_levels = site_levels;
            fit.reference_site = site_levels(ref);
            fit.mu_covariates = mu;
            fit.alpha = alpha;
            fit.beta_y = beta_y;
            fit.gamma = gamma;
            fit.delta = delta;
            fit.n_edges = n_edges;
            fit.n_sites = n_sites;
            fit.design_rank = rank(X);
            fit.design_columns = size(X, 2);
        end

        function Dc = resid_apply(fit, D, site, C)
            if ~isstruct(fit) || ~isfield(fit, 'gamma') || ~isfield(fit, 'delta') ...
                    || ~isfield(fit, 'mu_covariates')
                error('fit is not a site+covariate residualization parameter struct.');
            end
            D = double(D);
            C = double(C);
            site = site(:);
            n = size(D, 2);
            if numel(site) ~= n || size(C, 1) ~= n || size(C, 2) ~= 4
                error('D/site/C subject or covariate dimensions do not match.');
            end
            if size(fit.gamma, 1) ~= numel(fit.site_levels) ...
                    || size(fit.gamma, 2) ~= size(D, 1)
                error('fit.gamma has incompatible size.');
            end
            if size(fit.delta, 1) ~= 4 || size(fit.delta, 2) ~= size(D, 1)
                error('fit.delta has incompatible size.');
            end
            if any(~isfinite(D(:))) || any(~isfinite(C(:)))
                error('D/C contain non-finite values.');
            end
            [known, idx] = ismember(site, fit.site_levels);
            if any(~known)
                bad = find(~known, 1);
                error('Unknown site label %s at subject %d.', string(site(bad)), bad);
            end
            cov_part = (C - fit.mu_covariates) * fit.delta;
            Dc = D - fit.gamma(idx, :).' - cov_part.';
            if any(~isfinite(Dc(:)))
                error('Site+covariate-adjusted FC contains non-finite values.');
            end
        end

        function f = fit_fold(x_edges, y, site, covariates, tr, te, ...
                p_threshold, context, likelihood_penalty)
            if nargin < 9 || isempty(likelihood_penalty)
                likelihood_penalty = 'none';
            end
            tr = tr(:);
            te = te(:);
            fit = lcpm_core.resid_fit(x_edges(:, tr), y(tr), site(tr), ...
                covariates(tr, :));
            Dc_tr = lcpm_core.resid_apply(fit, x_edges(:, tr), site(tr), ...
                covariates(tr, :));
            Dc_te = lcpm_core.resid_apply(fit, x_edges(:, te), site(te), ...
                covariates(te, :));
            if ~all(isfinite(Dc_tr(:))) || ~all(isfinite(Dc_te(:)))
                error('%s: non-finite residualized FC.', context);
            end

            [rho, pval] = corr(Dc_tr.', y(tr), 'Type', 'Pearson');
            if any(~isfinite(rho)) || any(~isfinite(pval))
                error('%s: non-finite training rho/pval.', context);
            end
            pos_idx = find(pval < p_threshold & rho > 0);
            neg_idx = find(pval < p_threshold & rho < 0);
            if isempty(pos_idx) || isempty(neg_idx)
                error('%s p=%.1f: empty edge set (pos=%d, neg=%d).', ...
                    context, p_threshold, numel(pos_idx), numel(neg_idx));
            end

            FC_positive_train = sum(Dc_tr(pos_idx, :), 1).';
            FC_positive_test = sum(Dc_te(pos_idx, :), 1).';
            FC_negative_train = sum(Dc_tr(neg_idx, :), 1).';
            FC_negative_test = sum(Dc_te(neg_idx, :), 1).';
            A = [FC_positive_train, FC_negative_train];
            Btest = [FC_positive_test, FC_negative_test];
            mu = mean(A, 1);
            sd = std(A, 0, 1);
            if any(~(sd > 0)) || any(~isfinite(sd))
                error('%s p=%.1f: zero/non-finite feature SD.', context, p_threshold);
            end
            A = (A - mu) ./ sd;
            Btest = (Btest - mu) ./ sd;

            y_train = y(tr);
            n_pos_train = nnz(y_train == 1);
            n_neg_train = nnz(y_train == 0);
            if n_pos_train == 0 || n_neg_train == 0
                error('%s: training fold lacks a class.', context);
            end
            weights = ones(numel(tr), 1);
            weights(y_train == 0) = n_pos_train / n_neg_train;
            b = glm_fit(A, y_train, weights, likelihood_penalty);
            if numel(b) ~= 3 || any(~isfinite(b))
                error('%s p=%.1f: invalid glmfit coefficients.', context, p_threshold);
            end

            prob = 1 ./ (1 + exp(-([ones(numel(te), 1), Btest] * b)));
            if any(~isfinite(prob)) || any(prob < 0) || any(prob > 1)
                error('%s p=%.1f: invalid predicted probability.', context, p_threshold);
            end

            f = struct();
            f.oof_te = prob;
            f.n_pos = numel(pos_idx);
            f.n_neg = numel(neg_idx);
            f.beta = b;
        end

        function r = rep_cv(rep, x_edges, y, site, covariates, fold, p_threshold, cfg)
            n = numel(y);
            K = cfg.n_folds;
            oof = nan(n, 1);
            n_pos = nan(K, 1);
            n_neg = nan(K, 1);
            for k = 1:K
                tr = find(fold(:, rep) ~= k);
                te = find(fold(:, rep) == k);
                context = sprintf('rep=%d fold=%d', rep, k);
                f = lcpm_core.fit_fold(x_edges, y, site, covariates, tr, te, ...
                    p_threshold, context);
                oof(te) = f.oof_te;
                n_pos(k) = f.n_pos;
                n_neg(k) = f.n_neg;
            end
            if any(~isfinite(oof))
                bad = find(~isfinite(oof), 1);
                error('rep=%d: non-finite OOF at subject %d.', rep, bad);
            end
            auc = lcpm_core.auc(y, oof);
            if ~isfinite(auc)
                error('rep=%d: non-finite AUC.', rep);
            end
            r = struct('rep', rep, 'oof', oof, 'auc', auc, ...
                'n_pos', n_pos, 'n_neg', n_neg);
        end

        function r = count_selection(rep, x_edges, y, site, covariates, ...
                fold, p_threshold, cfg)
            n_edges = size(x_edges, 1);
            K = cfg.n_folds;
            sel_pos = zeros(n_edges, 1);
            sel_neg = zeros(n_edges, 1);
            for k = 1:K
                tr = find(fold(:, rep) ~= k);
                context = sprintf('selection rep=%d fold=%d', rep, k);
                fit = lcpm_core.resid_fit(x_edges(:, tr), y(tr), site(tr), ...
                    covariates(tr, :));
                Dc_tr = lcpm_core.resid_apply(fit, x_edges(:, tr), site(tr), ...
                    covariates(tr, :));
                if ~all(isfinite(Dc_tr(:)))
                    error('%s: non-finite residualized training FC.', context);
                end
                [rho, pval] = corr(Dc_tr.', y(tr), 'Type', 'Pearson');
                if any(~isfinite(rho)) || any(~isfinite(pval))
                    error('%s: non-finite rho/pval.', context);
                end
                pos = pval < p_threshold & rho > 0;
                neg = pval < p_threshold & rho < 0;
                if ~any(pos) || ~any(neg)
                    error('%s p=%.1f: empty edge set (pos=%d, neg=%d).', ...
                        context, p_threshold, nnz(pos), nnz(neg));
                end
                sel_pos = sel_pos + double(pos);
                sel_neg = sel_neg + double(neg);
            end
            r = struct('rep', rep, 'sel_pos', sel_pos, 'sel_neg', sel_neg);
        end

        function splits = make_label_splits(y, site, covariates, R, K, seed, max_attempts)
            y = y(:);
            site = site(:);
            n = numel(y);
            if numel(site) ~= n || size(covariates, 1) ~= n
                error('y/site/covariates dimensions do not match.');
            end
            if n < 20
                error('At least 20 subjects are required; got %d.', n);
            end
            if K >= n
                error('K=%d must be smaller than n=%d.', K, n);
            end
            site_levels = unique(site);
            max_site = max(site);
            fold = zeros(n, R);
            attempts = zeros(R, 1);
            class_counts = nan(R, K, 2);
            site_train_counts = nan(R, K, numel(site_levels));
            site_test_counts = nan(R, K, numel(site_levels));
            min_train_site = nan(R, K);
            min_train_site_positive = nan(R, K);
            n_train_site_one = nan(R, K);
            design_columns = nan(R, K);
            design_rank = nan(R, K);
            failure_counts = struct('missing_site', 0, 'class_failure', 0, ...
                'rank_failure', 0, 'other', 0);

            for rep = 1:R
                accepted = false;
                rep_attempt = 0;
                while ~accepted && rep_attempt < max_attempts
                    rep_attempt = rep_attempt + 1;
                    rng(seed + rep + 100000 * (rep_attempt - 1), 'twister');
                    f = zeros(n, 1);
                    for cls = [0, 1]
                        idx = find(y == cls);
                        nc = numel(idx);
                        p = idx(randperm(nc));
                        base = floor(nc / K);
                        rem = nc - base * K;
                        counts = base * ones(K, 1);
                        if rem > 0
                            take = randperm(K, rem);
                            counts(take) = counts(take) + 1;
                        end
                        assignment = repelem((1:K).', counts);
                        assignment = assignment(randperm(nc));
                        f(p) = assignment;
                    end
                    ok = true;
                    reason = "";
                    bad_site = NaN;
                    bad_fold = NaN;
                    for k = 1:K
                        te = find(f == k);
                        tr = find(f ~= k);
                        if isempty(te) || isempty(tr)
                            ok = false;
                            reason = "empty_fold";
                            bad_fold = k;
                            break
                        end
                        if ~any(y(te) == 1) || ~any(y(te) == 0) ...
                                || ~any(y(tr) == 1) || ~any(y(tr) == 0)
                            ok = false;
                            reason = "class_failure";
                            bad_fold = k;
                            break
                        end
                        site_te = unique(site(te));
                        site_tr = unique(site(tr));
                        missing = site_te(~ismember(site_te, site_tr));
                        if ~isempty(missing)
                            ok = false;
                            reason = "missing_site";
                            bad_site = missing(1);
                            bad_fold = k;
                            break
                        end
                        [rk, ~] = design_rank_full(y(tr), site(tr), covariates(tr, :));
                        if ~rk
                            ok = false;
                            reason = "rank_failure";
                            bad_fold = k;
                            break
                        end
                    end
                    if ok
                        accepted = true;
                        fold(:, rep) = f;
                        attempts(rep) = rep_attempt;
                        for k = 1:K
                            te = f == k;
                            class_counts(rep, k, 1) = nnz(y(te) == 1);
                            class_counts(rep, k, 2) = nnz(y(te) == 0);
                            c = accumarray(site(te), 1, [max_site, 1]);
                            c = c(site_levels);
                            site_test_counts(rep, k, :) = reshape(c, 1, 1, numel(site_levels));
                            ct = accumarray(site(~te), 1, [max_site, 1]);
                            ct = ct(site_levels);
                            site_train_counts(rep, k, :) = reshape(ct, 1, 1, numel(site_levels));
                            min_train_site(rep, k) = min(ct);
                            pos = ct(ct > 0);
                            if isempty(pos)
                                min_train_site_positive(rep, k) = NaN;
                            else
                                min_train_site_positive(rep, k) = min(pos);
                            end
                            n_train_site_one(rep, k) = nnz(ct == 1);
                            [~, cols] = design_rank_full(y(~te), site(~te), covariates(~te, :));
                            design_columns(rep, k) = cols;
                            design_rank(rep, k) = rank_design(y(~te), site(~te), ...
                                covariates(~te, :));
                        end
                    else
                        if reason == "missing_site"
                            failure_counts.missing_site = failure_counts.missing_site + 1;
                        elseif reason == "class_failure"
                            failure_counts.class_failure = failure_counts.class_failure + 1;
                        elseif reason == "rank_failure"
                            failure_counts.rank_failure = failure_counts.rank_failure + 1;
                        else
                            failure_counts.other = failure_counts.other + 1;
                        end
                    end
                end
                if ~accepted
                    error(['Label-stratified split rep=%d failed after %d attempts; ', ...
                           'last reason=%s, fold=%d, site=%s.'], rep, rep_attempt, ...
                        reason, bad_fold, string(bad_site));
                end
            end

            splits = struct();
            splits.fold = fold;
            splits.attempts = attempts;
            splits.class_counts = class_counts;
            splits.site_train_counts = site_train_counts;
            splits.site_test_counts = site_test_counts;
            splits.min_train_site = min_train_site;
            splits.min_train_site_positive = min_train_site_positive;
            splits.n_train_site_one = n_train_site_one;
            splits.design_columns = design_columns;
            splits.design_rank = design_rank;
            splits.failure_counts = failure_counts;
            splits.n = n;
            splits.R = R;
            splits.K = K;
            splits.seed = seed;
            splits.site_levels = site_levels;
            splits.seed_rule = 'rng(seed + rep + 100000*(attempt-1), ''twister'')';
            splits.max_attempts = max_attempts;
            splits.total_attempts = sum(attempts);
            splits.total_retries = sum(attempts - 1);
            splits.max_attempt_used = max(attempts);
            splits.min_train_site_overall = min(min_train_site(:));
            splits.min_train_site_positive_overall = min(min_train_site_positive(:));
            splits.n_train_site_one_total = sum(n_train_site_one(:));
        end

        function [fold, info] = make_one_fold(y, site, covariates, K, seed_base, max_attempts)
            y = y(:);
            site = site(:);
            n = numel(y);
            if numel(site) ~= n || size(covariates, 1) ~= n
                error('y/site/covariates dimensions do not match.');
            end
            if any(~(y == 0 | y == 1))
                error('y must be 0/1.');
            end
            site_levels = unique(site);
            max_site = max(site);
            ns = numel(site_levels);
            failure_counts = struct('missing_site', 0, 'class_failure', 0, ...
                'rank_failure', 0, 'other', 0);
            last_reason = "";
            last_bad_site = NaN;
            last_bad_fold = NaN;

            info = struct();
            info.ok = false;
            info.attempts = 0;
            info.failure_counts = failure_counts;
            info.reason = "";
            info.last_bad_site = NaN;
            info.last_bad_fold = NaN;
            info.min_train_site = NaN;
            info.min_train_site_positive = NaN;
            info.n_train_site_one = NaN;
            info.design_columns = nan(K, 1);
            info.design_rank = nan(K, 1);
            info.site_train_counts = nan(K, ns);

            for attempt = 1:max_attempts
                rng(seed_base + 100000 * (attempt - 1), 'twister');
                f = zeros(n, 1);
                for cls = [0, 1]
                    idx = find(y == cls);
                    nc = numel(idx);
                    p = idx(randperm(nc));
                    base = floor(nc / K);
                    rem = nc - base * K;
                    counts = base * ones(K, 1);
                    if rem > 0
                        take = randperm(K, rem);
                        counts(take) = counts(take) + 1;
                    end
                    assignment = repelem((1:K).', counts);
                    assignment = assignment(randperm(nc));
                    f(p) = assignment;
                end

                ok = true;
                reason = "";
                bad_site = NaN;
                bad_fold = NaN;
                for k = 1:K
                    te = f == k;
                    tr = ~te;
                    if isempty(te) || isempty(tr)
                        ok = false;
                        reason = "empty_fold";
                        bad_fold = k;
                        break
                    end
                    if ~any(y(te) == 1) || ~any(y(te) == 0) ...
                            || ~any(y(tr) == 1) || ~any(y(tr) == 0)
                        ok = false;
                        reason = "class_failure";
                        bad_fold = k;
                        break
                    end
                    site_te = unique(site(te));
                    site_tr = unique(site(tr));
                    missing = site_te(~ismember(site_te, site_tr));
                    if ~isempty(missing)
                        ok = false;
                        reason = "missing_site";
                        bad_site = missing(1);
                        bad_fold = k;
                        break
                    end
                    [rk, ~] = design_rank_full(y(tr), site(tr), covariates(tr, :));
                    if ~rk
                        ok = false;
                        reason = "rank_failure";
                        bad_fold = k;
                        break
                    end
                end

                if ok
                    site_train_counts = nan(K, ns);
                    min_train_site = nan(K, 1);
                    min_train_site_positive = nan(K, 1);
                    n_train_site_one = nan(K, 1);
                    design_columns = nan(K, 1);
                    design_rank = nan(K, 1);
                    for k = 1:K
                        tr = f ~= k;
                        ct = accumarray(site(tr), 1, [max_site, 1]);
                        ct = ct(site_levels);
                        site_train_counts(k, :) = reshape(ct, 1, ns);
                        min_train_site(k) = min(ct);
                        pos = ct(ct > 0);
                        min_train_site_positive(k) = min(pos);
                        n_train_site_one(k) = nnz(ct == 1);
                        [~, cols] = design_rank_full(y(tr), site(tr), covariates(tr, :));
                        design_columns(k) = cols;
                        design_rank(k) = rank_design(y(tr), site(tr), covariates(tr, :));
                    end
                    info.ok = true;
                    info.attempts = attempt;
                    info.failure_counts = failure_counts;
                    info.reason = "ok";
                    info.min_train_site = min(min_train_site);
                    info.min_train_site_positive = min(min_train_site_positive);
                    info.n_train_site_one = sum(n_train_site_one);
                    info.design_columns = design_columns;
                    info.design_rank = design_rank;
                    info.site_train_counts = site_train_counts;
                    fold = f;
                    return
                end

                if reason == "missing_site"
                    failure_counts.missing_site = failure_counts.missing_site + 1;
                elseif reason == "class_failure"
                    failure_counts.class_failure = failure_counts.class_failure + 1;
                elseif reason == "rank_failure"
                    failure_counts.rank_failure = failure_counts.rank_failure + 1;
                else
                    failure_counts.other = failure_counts.other + 1;
                end
                last_reason = reason;
                last_bad_site = bad_site;
                last_bad_fold = bad_fold;
            end

            info.ok = false;
            info.attempts = max_attempts;
            info.failure_counts = failure_counts;
            info.reason = last_reason;
            info.last_bad_site = last_bad_site;
            info.last_bad_fold = last_bad_fold;
            fold = [];
        end

        function splits = make_sharp_splits(y, site, covariates, J, K, seed, ...
                max_half_attempts, max_inner_attempts)
            y = y(:);
            site = site(:);
            n = numel(y);
            if numel(site) ~= n || size(covariates, 1) ~= n
                error('y/site/covariates dimensions do not match.');
            end
            site_levels = unique(site);
            max_site = max(site);

            splits = struct();
            splits.J = J;
            splits.K = K;
            splits.seed = seed;
            splits.max_half_attempts = max_half_attempts;
            splits.max_inner_attempts = max_inner_attempts;
            splits.n = n;
            splits.site_levels = site_levels;
            splits.half = cell(J, 1);
            total_half_attempts = 0;
            total_inner_attempts = 0;

            for j = 1:J
                accepted = false;
                half_attempt = 0;
                foldA = [];
                foldB = [];
                while ~accepted && half_attempt < max_half_attempts
                    half_attempt = half_attempt + 1;
                    total_half_attempts = total_half_attempts + 1;
                    rng(seed + 100000 * j + half_attempt, 'twister');
                    A = [];
                    B = [];
                    for cls = [0, 1]
                        idx = find(y == cls);
                        p = idx(randperm(numel(idx)));
                        nA = floor(numel(idx) / 2);
                        if mod(numel(idx), 2) == 1 && rand < 0.5
                            nA = nA + 1;
                        end
                        A = [A; p(1:nA)];
                        B = [B; p(nA+1:end)];
                    end
                    A = sort(A);
                    B = sort(B);
                    if numel(A) + numel(B) ~= n || ~isempty(intersect(A, B))
                        error('Internal half split error at j=%d.', j);
                    end
                    ca = accumarray(site(A), 1, [max_site, 1]);
                    cb = accumarray(site(B), 1, [max_site, 1]);
                    ca = ca(site_levels);
                    cb = cb(site_levels);
                    if any(ca == 1) || any(cb == 1)
                        continue
                    end
                    if ~any(y(A) == 1) || ~any(y(A) == 0) ...
                            || ~any(y(B) == 1) || ~any(y(B) == 0)
                        continue
                    end

                    ok_inner = false;
                    inner_attempt = 0;
                    while ~ok_inner && inner_attempt < max_inner_attempts
                        inner_attempt = inner_attempt + 1;
                        total_inner_attempts = total_inner_attempts + 1;
                        foldA = make_label_folds(y(A), K);
                        foldB = make_label_folds(y(B), K);
                        ok_inner = half_inner_ok(A, foldA, y, site, covariates, K) ...
                            && half_inner_ok(B, foldB, y, site, covariates, K);
                    end
                    if ok_inner
                        accepted = true;
                        h = struct();
                        h.j = j;
                        h.A = A;
                        h.B = B;
                        h.foldA = foldA;
                        h.foldB = foldB;
                        h.half_attempt = half_attempt;
                        h.inner_attempt = inner_attempt;
                        h.seed = seed + 100000 * j + half_attempt;
                        h.site_counts_A = ca;
                        h.site_counts_B = cb;
                        h.nA = numel(A);
                        h.nB = numel(B);
                        splits.half{j} = h;
                    end
                end
                if ~accepted
                    error(['SHARP splits: j=%d failed after %d half attempts and %d ', ...
                           'inner attempts.'], j, half_attempt, inner_attempt);
                end
            end
            splits.total_half_attempts = total_half_attempts;
            splits.total_inner_attempts = total_inner_attempts;
            splits.max_half_attempt_used = max(cellfun(@(h) h.half_attempt, splits.half));
            splits.max_inner_attempt_used = max(cellfun(@(h) h.inner_attempt, splits.half));
        end

        function out = sharp_models(j, hsplit, x_edges, x_keep_all, y, site, ...
                covariates, p_threshold, K)
            n_net = numel(x_keep_all);
            whole_auc = nan(2, K);
            lesion_auc = nan(n_net, 2, K);

            for h = 1:2
                if h == 1
                    idx = hsplit.A;
                    fold = hsplit.foldA;
                else
                    idx = hsplit.B;
                    fold = hsplit.foldB;
                end
                for k = 1:K
                    te = idx(fold == k);
                    tr = idx(fold ~= k);
                    context = sprintf('split=%d half=%d fold=%d', j, h, k);
                    fw = lcpm_core.fit_fold(x_edges, y, site, covariates, ...
                        tr, te, p_threshold, [context ' whole'], 'jeffreys-prior');
                    whole_auc(h, k) = lcpm_core.auc(y(te), fw.oof_te);
                    if ~isfinite(whole_auc(h, k))
                        error('%s: non-finite whole AUC.', context);
                    end
                    for n = 1:n_net
                        context_n = sprintf('%s lesion=%d', context, n);
                        fl = lcpm_core.fit_fold(x_keep_all{n}, y, site, covariates, ...
                            tr, te, p_threshold, context_n, 'jeffreys-prior');
                        lesion_auc(n, h, k) = lcpm_core.auc(y(te), fl.oof_te);
                        if ~isfinite(lesion_auc(n, h, k))
                            error('%s: non-finite lesion AUC.', context_n);
                        end
                    end
                end
            end

            D = nan(n_net, 2);
            for n = 1:n_net
                for h = 1:2
                    w = reshape(whole_auc(h, :), 1, K);
                    l = reshape(lesion_auc(n, h, :), 1, K);
                    D(n, h) = mean(w - l);
                end
            end

            out = struct();
            out.j = j;
            out.whole_auc = whole_auc;
            out.lesion_auc = lesion_auc;
            out.D = D;
        end

        function [z, p, mean_delta, sigma0, rho0] = sharp_test(D)
            D = double(D);
            if size(D, 2) ~= 2
                error('D must be J x 2.');
            end
            J = size(D, 1);
            if J < 2 || any(~isfinite(D(:)))
                z = NaN;
                p = NaN;
                mean_delta = NaN;
                sigma0 = NaN;
                rho0 = NaN;
                return
            end
            mean_delta = mean(D(:));
            sigma2_mm = mean((D(:, 1) - D(:, 2)) .^ 2) / 2;
            if ~(sigma2_mm > 0) || ~isfinite(sigma2_mm)
                z = NaN;
                p = NaN;
                mean_delta = NaN;
                sigma0 = NaN;
                rho0 = NaN;
                return
            end
            [sigma0, rho0] = lcpm_core.sharp_fit(D, 0.0);
            var0 = sigma0 * (1 / (2 * J) + (J - 1) / J * rho0);
            if ~(var0 > 0) || ~isfinite(var0) || ~isfinite(sigma0) || ~isfinite(rho0)
                z = NaN;
                p = NaN;
                mean_delta = NaN;
                sigma0 = NaN;
                rho0 = NaN;
                return
            end
            z = mean_delta / sqrt(var0);
            p = 2 * normcdf(-abs(z));
        end

        function [sigma2, rho] = sharp_fit(D, mean_value)
            D = double(D);
            J = size(D, 1);
            dA = D(:, 1);
            dB = D(:, 2);
            s = dA + dB;
            centred = mean(D(:)) - mean_value;

            ss1 = 2.0 * J * centred ^ 2;
            ss2 = 0.5 * sum((s - mean(s)) .^ 2);
            ss3 = 0.5 * sum((dA - dB) .^ 2);
            q1 = ss1;
            q2 = ss2;
            q3 = ss3;

            rho_max = 0.499;
            a = J - 1;
            cubic = [4.0 * a ^ 2 * q3, ...
                     2.0 * a * (a * q2 - q1 - (J - 2) * q3), ...
                     a * (3.0 * q1 + 3.0 * q2 - q3), ...
                     q2 - a * q1];
            candidates = [0.0; rho_max];
            if any(cubic ~= 0)
                candidates = [candidates; real(roots(cubic))];
            end
            candidates = min(max(candidates, 0.0), rho_max);

            deviance = zeros(numel(candidates), 1);
            for i = 1:numel(candidates)
                deviance(i) = sharp_deviance(candidates(i), ss1, ss2, ss3, J);
            end
            [~, k] = min(deviance);
            rho = candidates(k);
            dim = 2 * J;
            lam = [1 + 2 * (J - 1) * rho; 1 - 2 * rho; 1];
            q = [ss1; ss2; ss3];
            qq = sum(q ./ lam);
            if ~isfinite(qq) || qq <= 0
                sigma2 = NaN;
            else
                sigma2 = qq / dim;
            end
        end

        function [lo, hi] = sharp_ci(D, level)
            if nargin < 2 || isempty(level)
                level = 0.95;
            end
            D = double(D);
            if size(D, 2) ~= 2
                error('D must be J x 2.');
            end
            J = size(D, 1);
            if J < 2 || any(~isfinite(D(:))) || ~(level > 0 && level < 1)
                lo = NaN;
                hi = NaN;
                return
            end
            [z0, ~, ~, ~, ~] = lcpm_core.sharp_test(D);
            if ~isfinite(z0)
                lo = NaN;
                hi = NaN;
                return
            end
            mu_hat = mean(D(:));
            z_crit = norminv(1 - (1 - level) / 2);
            sigma2_mm = mean((D(:, 1) - D(:, 2)) .^ 2) / 2;
            step0 = sqrt(sigma2_mm * (1 / (2 * J)));
            if ~(step0 > 0) || ~isfinite(step0)
                step0 = max(abs(mu_hat), 1.0);
            end
            lo = root_side(D, mu_hat, -step0, z_crit);
            hi = root_side(D, mu_hat, step0, z_crit);
        end

        function pool = ensure_pool(cfg)
            try
                pool = gcp('nocreate');
                if isempty(pool)
                    c = parcluster('local');
                    if c.NumWorkers < cfg.n_workers
                        c.NumWorkers = cfg.n_workers;
                    end
                    pool = parpool(c, cfg.n_workers);
                end
                fprintf('Parallel pool: %d workers.\n', pool.NumWorkers);
                try
                    fp = parfevalOnAll(pool, @addpath, 0, cfg.code_dir);
                    wait(fp);
                catch werr
                    fprintf('Could not add code directory on workers: %s\n', werr.message);
                end
            catch err
                fprintf('Parallel pool unavailable (%s); parfor runs serially.\n', err.message);
                pool = [];
            end
        end
    end
end

function r = average_ranks(x)
    n = numel(x);
    [~, order] = sort(x);
    group = cumsum([true; diff(x(order)) ~= 0]);
    counts = accumarray(group, 1);
    last = cumsum(counts);
    first = last - counts + 1;
    group_rank = (first + last) / 2;
    r = zeros(n, 1);
    r(order) = group_rank(group);
end

function b = glm_fit(A, y, w, likelihood_penalty)
    warn_state = warning('off', 'all');
    try
        if strcmpi(likelihood_penalty, 'none')
            b = glmfit(A, y, 'binomial', 'weights', w, ...
                'constant', 'on');
        else
            penalty_options = statset('MaxIter', 1000);
            b = glmfit(A, y, 'binomial', 'weights', w, ...
                'constant', 'on', ...
                'LikelihoodPenalty', likelihood_penalty, ...
                'Options', penalty_options);
        end
    catch err
        warning(warn_state);
        rethrow(err);
    end
    warning(warn_state);
end

function [ok, cols] = design_rank_full(y, site, C)
    levels = unique(site);
    ns = numel(levels);
    n = numel(y);
    cols = 2 + (ns - 1) + 4;
    X = zeros(n, cols);
    X(:, 1) = 1;
    X(:, 2) = y;
    for s = 1:(ns - 1)
        X(:, 2 + s) = double(site == levels(s)) - double(site == levels(ns));
    end
    X(:, (2 + ns - 1) + (1:4)) = C - mean(C, 1);
    ok = rank(X) == cols;
end

function r = rank_design(y, site, C)
    levels = unique(site);
    ns = numel(levels);
    n = numel(y);
    X = zeros(n, 2 + (ns - 1) + 4);
    X(:, 1) = 1;
    X(:, 2) = y;
    for s = 1:(ns - 1)
        X(:, 2 + s) = double(site == levels(s)) - double(site == levels(ns));
    end
    X(:, (2 + ns - 1) + (1:4)) = C - mean(C, 1);
    r = rank(X);
end

function fold = make_label_folds(y, K)
    n = numel(y);
    fold = zeros(n, 1);
    for cls = [0, 1]
        idx = find(y == cls);
        nc = numel(idx);
        p = idx(randperm(nc));
        base = floor(nc / K);
        rem = nc - base * K;
        counts = base * ones(K, 1);
        if rem > 0
            take = randperm(K, rem);
            counts(take) = counts(take) + 1;
        end
        assignment = repelem((1:K).', counts);
        assignment = assignment(randperm(nc));
        fold(p) = assignment;
    end
end

function ok = half_inner_ok(idx, fold, y, site, covariates, K)
    ok = true;
    for k = 1:K
        te = idx(fold == k);
        tr = idx(fold ~= k);
        if isempty(te) || isempty(tr)
            ok = false;
            return
        end
        if ~any(y(te) == 1) || ~any(y(te) == 0) ...
                || ~any(y(tr) == 1) || ~any(y(tr) == 0)
            ok = false;
            return
        end
        site_te = unique(site(te));
        site_tr = unique(site(tr));
        if ~all(ismember(site_te, site_tr))
            ok = false;
            return
        end
        [rk, ~] = design_rank_full(y(tr), site(tr), covariates(tr, :));
        if ~rk
            ok = false;
            return
        end
    end
end

function dev = sharp_deviance(rho, q1, q2, q3, J)
    a = J - 1;
    lam = [1 + 2 * a * rho; 1 - 2 * rho; 1];
    mult = [1; a; J];
    q = [q1; q2; q3];
    if any(lam <= 0)
        dev = Inf;
        return
    end
    qq = sum(q ./ lam);
    if ~isfinite(qq) || qq <= 0
        dev = Inf;
        return
    end
    dev = 2 * J * log(qq / (2 * J)) + sum(mult .* log(lam));
end

function root = root_side(D, mu_hat, step, z_crit)
    near = mu_hat;
    bracketed = false;
    root = NaN;
    for outer = 1:60
        far = mu_hat + step;
        f_far = excess(D, far, z_crit);
        if isfinite(f_far) && f_far > 0
            a = far;
            b = near;
            fb = excess(D, b, z_crit);
            if ~(fb <= 0)
                break
            end
            bracketed = true;
            for it = 1:200
                mid = (a + b) / 2;
                fm = excess(D, mid, z_crit);
                if fm > 0
                    a = mid;
                else
                    b = mid;
                end
                if abs(b - a) <= 1e-13 * max(1, abs(mid))
                    root = mid;
                    break
                end
            end
            if ~isfinite(root)
                root = (a + b) / 2;
            end
            break
        end
        near = far;
        step = step * 2;
        if ~isfinite(step) || step == 0
            break
        end
    end
    if ~bracketed
        root = sign(step) * Inf;
    end
end

function value = excess(D, mu0, z_crit)
    z = z_at_mean(D, mu0);
    if ~isfinite(z)
        value = NaN;
    else
        value = abs(z) - z_crit;
    end
end

function z = z_at_mean(D, mu0)
    J = size(D, 1);
    [sigma2, rho] = lcpm_core.sharp_fit(D, mu0);
    if ~isfinite(sigma2) || ~isfinite(rho)
        z = NaN;
        return
    end
    var = sigma2 * (1 / (2 * J) + (J - 1) / J * rho);
    if ~(var > 0) || ~isfinite(var)
        z = NaN;
        return
    end
    z = (mean(D(:)) - mu0) / sqrt(var);
end
