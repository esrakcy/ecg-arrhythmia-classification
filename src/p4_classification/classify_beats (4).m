function out = classify_beats(ds1_path, ds2_path, out_path)
% CLASSIFY_BEATS AAMI beat classification using weighted LDA (DS1 -> DS2).
%   out = classify_beats() uses default paths under p3_segmentation_features
%   and saves results/tahmin.mat.

    if nargin < 1 || isempty(ds1_path)
        ds1_path = resolve_feature_file('DS1_train_features.mat');
    end
    if nargin < 2 || isempty(ds2_path)
        ds2_path = resolve_feature_file('DS2_test_features.mat');
    end
    if nargin < 3 || isempty(out_path)
        repo_root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
        if isempty(repo_root) || ~isfolder(fullfile(repo_root, 'src'))
            repo_root = pwd;
        end
        out_path = fullfile(repo_root, 'results', 'tahmin.mat');
    end

    s1 = load(ds1_path, 'DS1_norm');
    s2 = load(ds2_path, 'DS2_norm');
    assert(isfield(s1, 'DS1_norm'), 'DS1_norm bulunamadi: %s', ds1_path);
    assert(isfield(s2, 'DS2_norm'), 'DS2_norm bulunamadi: %s', ds2_path);

    T1 = s1.DS1_norm;
    T2 = s2.DS2_norm;

    meta_cols = {'record_id', 'r_index', 'label_aami'};
    feat_cols = setdiff(T1.Properties.VariableNames, meta_cols, 'stable');

    X_tr_raw = double(table2array(T1(:, feat_cols)));
    X_te_raw = double(table2array(T2(:, feat_cols)));
    y_tr_raw = map_aami_labels(T1.label_aami);

    % Gecerli siniflar ve sonlu satirlar
    valid_tr = ismember(y_tr_raw, 1:5) & all(isfinite(X_tr_raw), 2) & isfinite(y_tr_raw);
    X_tr = X_tr_raw(valid_tr, :);
    y_tr = y_tr_raw(valid_tr);

    % Test tarafinda NaN/Inf varsa sutun medyani ile doldur
    X_te = X_te_raw;
    for col = 1:size(X_te, 2)
        bad = ~isfinite(X_te(:, col));
        if any(bad)
            med_val = median(X_tr(isfinite(X_tr(:, col)), col), 'omitnan');
            if ~isfinite(med_val), med_val = 0; end
            X_te(bad, col) = med_val;
        end
    end

    present_classes = unique(y_tr(:))';
    n_cls = numel(present_classes);
    n_tr = numel(y_tr);

    % Dengeli sinif agirliklari
    w_tr = ones(n_tr, 1);
    for c = present_classes
        idx_c = (y_tr == c);
        cnt_c = sum(idx_c);
        if cnt_c > 0
            w_tr(idx_c) = n_tr / (n_cls * cnt_c);
        end
    end

    mdl = fitcdiscr(X_tr, y_tr, ...
        'DiscrimType', 'linear', ...
        'ClassNames', present_classes, ...
        'Weights', w_tr, ...
        'FillCoeffs', 'off');

    [pred_col, score_mat] = predict(mdl, X_te);

    yPred = double(pred_col(:))';   % 1 x N_test
    score = double(score_mat)';     % C x N_test

    assert(all(isfinite(yPred)), 'yPred icinde NaN veya Inf var.');
    assert(all(isfinite(score(:))), 'score icinde NaN veya Inf var.');

    out_dir = fileparts(out_path);
    if ~isempty(out_dir) && ~isfolder(out_dir)
        mkdir(out_dir);
    end
    save(out_path, 'yPred', 'score');

    out = struct();
    out.yPred = yPred;
    out.score = score;
    out.out_path = out_path;
    out.present_classes = present_classes;
end

function y_num = map_aami_labels(raw_lbl)
    if isnumeric(raw_lbl)
        y_num = double(raw_lbl(:));
        return;
    end
    s = upper(strtrim(string(raw_lbl(:))));
    y_num = zeros(numel(s), 1);
    y_num(ismember(s, ["1","N","L","R","E","J"])) = 1;
    y_num(ismember(s, ["2","A","A_BEAT","J","S"])) = 2;
    y_num(ismember(s, ["3","V","E_BEAT"])) = 3;
    y_num(ismember(s, ["4","F"])) = 4;
    y_num(ismember(s, ["5","/","F_BEAT","Q"])) = 5;
end

function fpath = resolve_feature_file(fname)
    here = fileparts(mfilename('fullpath'));
    candidates = {
        fullfile(pwd, fname), ...
        fullfile(here, '..', 'p3_segmentation_features', fname), ...
        fullfile(pwd, 'src', 'p3_segmentation_features', fname), ...
        fullfile('/MATLAB Drive', fname), ...
        fullfile('/MATLAB Drive', 'src', 'p3_segmentation_features', fname)
    };
    for i = 1:numel(candidates)
        if isfile(candidates{i})
            fpath = candidates{i};
            return;
        end
    end
    error('Ozellik dosyasi bulunamadi: %s', fname);
end