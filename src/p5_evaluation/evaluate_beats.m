function res = evaluate_beats(pred_path, ds2_path)
% EVALUATE_BEATS  Part 5: evaluate the AAMI beat predictions on DS2.
%
%   res = EVALUATE_BEATS() compares results/tahmin.mat (yPred from Part 4)
%   (both files must come from the same Part 3 run)
%   with the true labels in results/features/DS2_test_features.mat and
%   returns:
%     res.accuracy - overall accuracy
%     res.cm       - 5x5 confusion matrix (rows = true, cols = predicted,
%                    order N, S, V, F, Q)
%     res.table    - per-class TrueCount, PredCount, Precision (+P),
%                    Recall (Se) and F1
%     res.per_record - error analysis per DS2 record (see per_record_errors)
%   The confusion matrix is also saved as
%   results/figures/confusion_matrix_DS2.png, the per-record analysis as
%   results/p5_per_record_errors.csv and results/figures/p5_per_record_se.png.
%   Q has no beats (excluded in Part 3), so its metrics are NaN.

    root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    if nargin < 1 || isempty(pred_path), pred_path = fullfile(root, 'results', 'tahmin.mat'); end
    if nargin < 2 || isempty(ds2_path)
        ds2_path = fullfile(root, 'results', 'features', 'DS2_test_features.mat');
    end

    p = load(pred_path, 'yPred');
    assert(isfield(p, 'yPred'), 'yPred not found in %s', pred_path);
    y_pred = double(p.yPred(:));

    s2 = load(ds2_path, 'DS2_norm');
    assert(isfield(s2, 'DS2_norm'), 'DS2_norm not found in %s', ds2_path);
    y_true = map_aami_labels(s2.DS2_norm.label_aami);
    rec_ids = string(s2.DS2_norm.record_id);

    % Predictions and labels must describe the same beats
    assert(numel(y_pred) == numel(y_true), ...
        ['Length mismatch: %d predictions vs %d DS2 beats. ' ...
         'Re-run classify_beats with the same DS2 file.'], numel(y_pred), numel(y_true));

    valid = ismember(y_true, 1:5) & ismember(y_pred, 1:5);
    y_true = y_true(valid);
    y_pred = y_pred(valid);
    rec_ids = rec_ids(valid);

    class_ids = 1:5;
    class_names = {'N (1)', 'S (2)', 'V (3)', 'F (4)', 'Q (5)'};
    cm = confusionmat(y_true, y_pred, 'Order', class_ids);

    acc = sum(diag(cm)) / max(sum(cm(:)), 1);
    prec = nan(numel(class_ids), 1);
    rec  = nan(numel(class_ids), 1);
    f1   = nan(numel(class_ids), 1);

    for k = 1:numel(class_ids)
        tp = cm(k, k);
        fp = sum(cm(:, k)) - tp;
        fn = sum(cm(k, :)) - tp;
        if (tp + fp) > 0, prec(k) = tp / (tp + fp); end
        if (tp + fn) > 0, rec(k)  = tp / (tp + fn); end
        if ~isnan(prec(k)) && ~isnan(rec(k)) && (prec(k) + rec(k)) > 0
            f1(k) = 2 * prec(k) * rec(k) / (prec(k) + rec(k));
        end
    end

    f = figure('Name', 'AAMI Confusion Matrix (DS2)', 'Color', 'w', ...
               'Position', [100 100 640 520]);
    if isprop(f, 'Theme'), f.Theme = 'light'; end   % R2025a+: ignore dark desktop theme
    cc = confusionchart(f, cm, class_names, ...
        'Title', sprintf('DS2 Confusion Matrix (Acc: %.2f%%)', acc * 100), ...
        'RowSummary', 'row-normalized');
    sortClasses(cc, class_names);   % keep the AAMI order N, S, V, F, Q
    fig_dir = fullfile(root, 'results', 'figures');
    if ~isfolder(fig_dir), mkdir(fig_dir); end
    exportgraphics(f, fullfile(fig_dir, 'confusion_matrix_DS2.png'), 'Resolution', 150);

    tbl = table(class_names', sum(cm, 2), sum(cm, 1)', prec, rec, f1, ...
        'VariableNames', {'Class', 'TrueCount', 'PredCount', 'Precision', 'Recall', 'F1'});
    disp(tbl);

    per_record = per_record_errors(y_true, y_pred, rec_ids, root);

    res = struct('accuracy', acc, 'cm', cm, 'table', tbl, 'per_record', per_record);
end

function T = per_record_errors(y_true, y_pred, rec_ids, root)
% Error analysis per DS2 record (patient): which patients cause the errors?
%   results/p5_per_record_errors.csv    - per record: beats, accuracy and,
%                                         for N/S/V/F, true beats, detected
%                                         beats (TP) and Se in %
%   results/figures/p5_per_record_se.png - heatmap of Se per record and class
%                                         (empty cell: < 5 beats of that class)
    cls = 'NSVF';
    recs = unique(rec_ids, 'stable');
    n_rec = numel(recs);

    beats = zeros(n_rec, 1);
    acc   = zeros(n_rec, 1);
    n_true = zeros(n_rec, numel(cls));
    n_tp   = zeros(n_rec, numel(cls));
    for r = 1:n_rec
        idx = rec_ids == recs(r);
        beats(r) = sum(idx);
        acc(r) = 100 * mean(y_true(idx) == y_pred(idx));
        for c = 1:numel(cls)
            is_c = idx & y_true == c;
            n_true(r, c) = sum(is_c);
            n_tp(r, c)   = sum(is_c & y_pred == c);
        end
    end
    se = 100 * n_tp ./ n_true;          % NaN where the class does not occur

    T = table(recs, beats, acc, 'VariableNames', {'Record', 'Beats', 'Accuracy'});
    for c = 1:numel(cls)
        T.(['True_' cls(c)]) = n_true(:, c);
        T.(['TP_' cls(c)])   = n_tp(:, c);
        T.(['Se_' cls(c)])   = se(:, c);
    end
    writetable(T, fullfile(root, 'results', 'p5_per_record_errors.csv'));

    f = figure('Name', 'Per-record sensitivity (DS2)', 'Color', 'w', ...
               'Position', [100 100 620 760]);
    if isprop(f, 'Theme'), f.Theme = 'light'; end   % R2025a+: ignore dark desktop theme
    row_labels = compose('%s (%d)', recs, beats);
    se_plot = se;
    se_plot(n_true < 5) = NaN;          % too few beats for a meaningful Se
    h = heatmap(f, cellstr(num2cell(cls)), cellstr(row_labels), round(se_plot, 1), ...
        'Colormap', parula, 'ColorLimits', [0 100], ...
        'MissingDataLabel', '-', 'MissingDataColor', [0.95 0.95 0.95], ...
        'CellLabelFormat', '%.1f');
    h.Title = {'DS2 sensitivity (%) per record and class', ...
               '(empty: fewer than 5 beats of that class)'};
    h.XLabel = 'AAMI class';
    h.YLabel = 'Record (number of beats)';
    exportgraphics(f, fullfile(root, 'results', 'figures', 'p5_per_record_se.png'), ...
        'Resolution', 150);
end

function y_num = map_aami_labels(raw_lbl)
% AAMI class letter (or MIT-BIH beat code) -> class number 1..5.
% Case-sensitive on purpose: 'e'/'j' are escape beats (N), 'E' is a
% ventricular escape beat (V), 'J' is a junctional premature beat (S).
% Keep identical to map_aami_labels in src/p4_classification/classify_beats.m.
    if isnumeric(raw_lbl)
        y_num = double(raw_lbl(:));
        return;
    end
    s = strtrim(string(raw_lbl(:)));
    y_num = zeros(numel(s), 1);
    y_num(ismember(s, ["1", "N", "L", "R", "e", "j"])) = 1;
    y_num(ismember(s, ["2", "S", "A", "a", "J"]))      = 2;
    y_num(ismember(s, ["3", "V", "E"]))                = 3;
    y_num(ismember(s, ["4", "F"]))                     = 4;
    y_num(ismember(s, ["5", "Q", "/", "f"]))           = 5;
end
