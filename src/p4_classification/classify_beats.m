function out = classify_beats(ds1_path, ds2_path, out_path, method)
% CLASSIFY_BEATS  Part 4: AAMI beat classification, trained on DS1, applied to DS2.
%
%   out = CLASSIFY_BEATS() trains on results/features/DS1_train_features.mat,
%   predicts DS2 (results/features/DS2_test_features.mat) and saves
%     results/tahmin.mat           - yPred (1 x N_test, 1=N 2=S 3=V 4=F 5=Q)
%                                    and score (C x N_test, rows = out.class_ids)
%     results/classifier_model.mat - the trained model and its preprocessing,
%                                    so a new record can be classified later
%
%   out = CLASSIFY_BEATS(ds1_path, ds2_path, out_path, method) with method
%     'rusboost' (default) - RUSBoost ensemble of 150 decision trees
%     'lda'                - linear discriminant with balanced class weights
%                            (the first baseline, kept for comparison)
%
%   Features. Inter-patient classification is hard because every patient
%   has their own heart rate and beat shape. Each beat is therefore also
%   described relative to its own record (no labels are used, so this is
%   allowed for an unseen test patient):
%     - RR intervals divided by the record's median RR interval
%     - morphology features minus the record's median value
%   Model choice (feature set and classifier) was made with leave-one-record-
%   out cross-validation on DS1 only; DS2 is used only for the final test.
%   Q is not in the training data (see run_full_dataset_pipeline.m).

    root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    feat_dir = fullfile(root, 'results', 'features');
    if nargin < 1 || isempty(ds1_path), ds1_path = fullfile(feat_dir, 'DS1_train_features.mat'); end
    if nargin < 2 || isempty(ds2_path), ds2_path = fullfile(feat_dir, 'DS2_test_features.mat'); end
    if nargin < 3 || isempty(out_path), out_path = fullfile(root, 'results', 'tahmin.mat'); end
    if nargin < 4 || isempty(method), method = 'rusboost'; end
    method = lower(char(method));

    s1 = load(ds1_path, 'DS1_raw');
    s2 = load(ds2_path, 'DS2_raw');
    assert(isfield(s1, 'DS1_raw'), 'DS1_raw not found in %s', ds1_path);
    assert(isfield(s2, 'DS2_raw'), 'DS2_raw not found in %s', ds2_path);

    [X_tr, feat_names] = record_normalised_features(s1.DS1_raw);
    X_te = record_normalised_features(s2.DS2_raw);
    y_tr = map_aami_labels(s1.DS1_raw.label_aami);

    % Valid classes and finite rows only
    valid_tr = ismember(y_tr, 1:5) & all(isfinite(X_tr), 2);
    X_tr = X_tr(valid_tr, :);
    y_tr = y_tr(valid_tr);

    % z-score with DS1 statistics; NaN/Inf in DS2 -> training mean (0)
    mu = mean(X_tr, 1);
    sd = std(X_tr, 0, 1);
    sd(sd == 0) = 1;
    X_tr = (X_tr - mu) ./ sd;
    X_te = (X_te - mu) ./ sd;
    X_te(~isfinite(X_te)) = 0;

    class_ids = unique(y_tr(:))';

    rng_state = rng;            % RUSBoost under-samples at random:
    rng(1, 'twister');          % fix the seed so results are reproducible
    restore_rng = onCleanup(@() rng(rng_state)); %#ok<NASGU>

    switch method
        case 'rusboost'
            % Each tree is trained on a random subset in which every class
            % has as many beats as the smallest class (random under-sampling),
            % so the rare S, V and F classes are not swamped by N.
            mdl = fitcensemble(X_tr, y_tr, ...
                'Method', 'RUSBoost', ...
                'NumLearningCycles', 150, ...
                'Learners', templateTree('MaxNumSplits', 30), ...
                'LearnRate', 0.1, ...
                'ClassNames', class_ids);
        case 'lda'
            % Balanced class weights n / (n_classes * n_c)
            n_tr = numel(y_tr);
            w_tr = ones(n_tr, 1);
            for c = class_ids
                w_tr(y_tr == c) = n_tr / (numel(class_ids) * sum(y_tr == c));
            end
            mdl = fitcdiscr(X_tr, y_tr, ...
                'DiscrimType', 'pseudoLinear', ...
                'ClassNames', class_ids, ...
                'Weights', w_tr);
        otherwise
            error('Unknown method "%s". Use ''rusboost'' or ''lda''.', method);
    end

    [pred_col, score_mat] = predict(mdl, X_te);
    yPred = double(pred_col(:))';   % 1 x N_test
    score = double(score_mat)';     % C x N_test

    assert(all(isfinite(yPred)), 'yPred contains NaN or Inf.');

    out_dir = fileparts(out_path);
    if ~isempty(out_dir) && ~isfolder(out_dir), mkdir(out_dir); end
    save(out_path, 'yPred', 'score');

    model_path = fullfile(out_dir, 'classifier_model.mat');
    model = struct('mdl', compact(mdl), 'method', method, 'mu', mu, 'sd', sd, ...
                   'feature_names', {feat_names}, 'class_ids', class_ids);
    save(model_path, 'model');

    out = struct('yPred', yPred, 'score', score, 'out_path', out_path, ...
                 'model_path', model_path, 'method', method, ...
                 'class_ids', class_ids, 'present_classes', class_ids);
end

function [X, names] = record_normalised_features(T)
% Build the feature matrix from a Part 3 *_raw table (one row per beat).
%   rr_prev, rr_next, rr_local      absolute RR intervals (s)
%   *_rel                           RR / median rr_prev of the same record
%   <morphology>_c                  morphology - record median
    rr_names = {'rr_prev', 'rr_next', 'rr_local'};
    morph_names = setdiff(T.Properties.VariableNames(4:end), ...
        [rr_names, {'rr_ratio'}], 'stable');

    RR = T{:, rr_names};
    M  = T{:, morph_names};
    RR_rel = zeros(size(RR));
    M_c    = zeros(size(M));

    recs = string(T.record_id);
    for r = unique(recs, 'stable')'
        idx = recs == r;
        RR_rel(idx, :) = RR(idx, :) / median(T.rr_prev(idx));
        M_c(idx, :)    = M(idx, :) - median(M(idx, :), 1);
    end

    X = [RR, RR_rel, M_c];
    names = [rr_names, strcat(rr_names, '_rel'), strcat(morph_names, '_c')];
end

function y_num = map_aami_labels(raw_lbl)
% AAMI class letter (or MIT-BIH beat code) -> class number 1..5.
% Case-sensitive on purpose: 'e'/'j' are escape beats (N), 'E' is a
% ventricular escape beat (V), 'J' is a junctional premature beat (S).
% Keep identical to map_aami_labels in src/p5_evaluation/evaluate_beats.m.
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
