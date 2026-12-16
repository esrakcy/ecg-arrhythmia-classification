function res = evaluate_beats(pred_path, ds2_path)
% EVALUATE_BEATS Evaluate AAMI beat predictions (results/tahmin.mat) on DS2.

    here = fileparts(mfilename('fullpath'));

    if nargin < 1 || isempty(pred_path)
        pred_candidates = {
            fullfile(pwd, 'results', 'tahmin.mat'), ...
            fullfile(pwd, '..', '..', 'results', 'tahmin.mat'), ...
            fullfile(here, '..', '..', '..', 'results', 'tahmin.mat'), ...
            fullfile('/MATLAB Drive', 'results', 'tahmin.mat')
        };
        pred_path = resolve_existing_file(pred_candidates, 'Tahmin dosyasi (tahmin.mat)');
    end

    if nargin < 2 || isempty(ds2_path)
        ds2_candidates = {
            fullfile(here, '..', 'p3_segmentation_features', 'DS2_test_features.mat'), ...
            fullfile(pwd, 'DS2_test_features.mat'), ...
            fullfile(pwd, '..', 'p3_segmentation_features', 'DS2_test_features.mat'), ...
            fullfile(pwd, '..', '..', 'src', 'p3_segmentation_features', 'DS2_test_features.mat'), ...
            fullfile(here, '..', '..', '..', 'src', 'p3_segmentation_features', 'DS2_test_features.mat'), ...
            fullfile('/MATLAB Drive', 'src', 'p3_segmentation_features', 'DS2_test_features.mat'), ...
            fullfile('/MATLAB Drive', 'DS2_test_features.mat')
        };
        ds2_path = resolve_existing_file(ds2_candidates, 'DS2 ozellik dosyasi (DS2_test_features.mat)');
    end

    p = load(pred_path, 'yPred', 'score');
    assert(isfield(p, 'yPred'), 'yPred bulunamadi: %s', pred_path);
    y_pred = double(p.yPred(:));

    s2 = load(ds2_path, 'DS2_norm');
    assert(isfield(s2, 'DS2_norm'), 'DS2_norm bulunamadi: %s', ds2_path);
    T2 = s2.DS2_norm;

    y_true = map_aami_labels(T2.label_aami);
    n_min = min(numel(y_pred), numel(y_true));
    y_pred = y_pred(1:n_min);
    y_true = y_true(1:n_min);

    valid = ismember(y_true, 1:5) & ismember(y_pred, 1:5);
    y_true = y_true(valid);
    y_pred = y_pred(valid);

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

    figure('Name', 'AAMI Confusion Matrix (DS2)');
    confusionchart(cm, class_names, ...
        'Title', sprintf('DS2 Confusion Matrix (Acc: %.2f%%)', acc * 100));

    tbl = table(class_names', sum(cm, 2), sum(cm, 1)', prec, rec, f1, ...
        'VariableNames', {'Class', 'TrueCount', 'PredCount', 'Precision', 'Recall', 'F1'});
    disp(tbl);

    res = struct('accuracy', acc, 'cm', cm, 'table', tbl);
    if isfield(p, 'score')
        res.score_size = size(p.score);
    end
end

function fpath = resolve_existing_file(candidates, label)
    for i = 1:numel(candidates)
        if isfile(candidates{i})
            fpath = candidates{i};
            return;
        end
    end
    error('%s bulunamadi. Kontrol edilen yollar:\n%s', label, strjoin(candidates, newline));
end

function y_num = map_aami_labels(raw_lbl)
    if isnumeric(raw_lbl)
        y_num = double(raw_lbl(:));
        return;
    end
    s = upper(strtrim(string(raw_lbl(:))));
    y_num = zeros(numel(s), 1);
    y_num(ismember(s, ["1","N","L","R","E"])) = 1;
    y_num(ismember(s, ["2","A","A_BEAT","J","S"])) = 2;
    y_num(ismember(s, ["3","V","E_BEAT"])) = 3;
    y_num(ismember(s, ["4","F"])) = 4;
    y_num(ismember(s, ["5","/","F_BEAT","Q"])) = 5;
end
