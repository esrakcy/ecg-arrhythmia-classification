clear; clc;

fname1 = 'DS1_train_features.mat';
fname2 = 'DS2_test_features.mat';

ds1_path = '';
for p = {fullfile(pwd, fname1), fullfile('/MATLAB Drive', fname1), fullfile('/MATLAB Drive', 'src', 'p3_segmentation_features', fname1)}
    if isfile(p{1}), ds1_path = p{1}; break; end
end
if isempty(ds1_path) && isfolder('/MATLAB Drive')
    d = dir(fullfile('/MATLAB Drive', '**', fname1));
    if ~isempty(d), ds1_path = fullfile(d(1).folder, d(1).name); end
end

ds2_path = '';
for p = {fullfile(pwd, fname2), fullfile('/MATLAB Drive', fname2), fullfile('/MATLAB Drive', 'src', 'p3_segmentation_features', fname2)}
    if isfile(p{1}), ds2_path = p{1}; break; end
end
if isempty(ds2_path) && isfolder('/MATLAB Drive')
    d = dir(fullfile('/MATLAB Drive', '**', fname2));
    if ~isempty(d), ds2_path = fullfile(d(1).folder, d(1).name); end
end

assert(~isempty(ds1_path), 'DS1_train_features.mat bulunamadi.');
assert(~isempty(ds2_path), 'DS2_test_features.mat bulunamadi.');

if isfolder('/MATLAB Drive')
    results_dir = fullfile('/MATLAB Drive', 'results');
else
    results_dir = fullfile(pwd, 'results');
end
if ~exist(results_dir, 'dir'), mkdir(results_dir); end

s1 = load(ds1_path, 'DS1_norm');
s2 = load(ds2_path, 'DS2_norm');
T1 = s1.DS1_norm;
T2 = s2.DS2_norm;

meta_cols = {'record_id', 'r_index', 'label_aami'};
feat_cols = setdiff(T1.Properties.VariableNames, meta_cols, 'stable');

X_ds1 = double(table2array(T1(:, feat_cols)));
X_ds2 = double(table2array(T2(:, feat_cols)));

raw_lbl = T1.label_aami;
if isnumeric(raw_lbl)
    y_ds1 = double(raw_lbl(:));
else
    s = upper(strtrim(string(raw_lbl(:))));
    y_ds1 = zeros(numel(s), 1);
    y_ds1(ismember(s, ["1","N","L","R","E","J"])) = 1;
    y_ds1(ismember(s, ["2","A","A_BEAT","J","S"])) = 2;
    y_ds1(ismember(s, ["3","V","E_BEAT"])) = 3;
    y_ds1(ismember(s, ["4","F"])) = 4;
    y_ds1(ismember(s, ["5","/","F_BEAT","Q"])) = 5;
end

valid_mask = ismember(y_ds1, 1:5);
X_ds1 = X_ds1(valid_mask, :);
y_ds1 = y_ds1(valid_mask);

present_classes = unique(y_ds1(:))';
n_cls   = numel(present_classes);
n_train = numel(y_ds1);
obs_w   = ones(n_train, 1);

for c = present_classes
    idx_c = (y_ds1 == c);
    cnt_c = sum(idx_c);
    obs_w(idx_c) = n_train / (n_cls * cnt_c);
end

model = fitcdiscr(X_ds1, y_ds1, ...
    'DiscrimType', 'linear', ...
    'ClassNames', present_classes, ...
    'Weights', obs_w, ...
    'FillCoeffs', 'off');

[yPred_raw, score_mat] = predict(model, X_ds2);
v_col = find(model.ClassNames == 3, 1);
n     = size(X_ds2, 1);
yPred = reshape(double(yPred_raw), 1, n);
if ~isempty(v_col)
    score = reshape(double(score_mat(:, v_col)), 1, n);
else
    score = zeros(1, n);
end

out_file = fullfile(results_dir, 'tahmin.mat');
save(out_file, 'yPred', 'score');
disp(size(yPred))
disp(unique(yPred))
disp([sum(isnan(yPred(:))), sum(isinf(yPred(:))), sum(isnan(score(:)) | isinf(score(:)))])