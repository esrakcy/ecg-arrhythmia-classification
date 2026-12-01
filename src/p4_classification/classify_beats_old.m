% classify_beats.m
% MIT-BIH DS1 / DS2 AAMI siniflandirma ve agirlikli LDA tahmin dosyasi (results/tahmin.mat) uretimi.

clear; clc;

%% 1. Klasorler ve DS1 / DS2 Kayit Listeleri
repo_root   = fileparts(fileparts(fileparts(mfilename('fullpath'))));
data_dir    = fullfile(repo_root, 'data', 'mitdb');
results_dir = fullfile(repo_root, 'results');
if ~exist(results_dir, 'dir'), mkdir(results_dir); end

ds1_ids = [101, 106, 108, 109, 112, 114, 115, 116, 118, 119, ...
    122, 124, 201, 203, 205, 207, 208, 209, 215, 220, 223, 230];
ds2_ids = [100, 103, 105, 111, 113, 117, 121, 123, 200, 202, ...
    210, 212, 213, 214, 219, 221, 222, 228, 231, 232, 233, 234];

%% 2. DS1 ve DS2 Verilerinden Ozellik Cikarimi
[X_ds1, y_ds1] = extract_features(data_dir, ds1_ids);
[X_ds2, ~]     = extract_features(data_dir, ds2_ids);

%% 3. Agirlikli LDA Model Egitimi (Yalnizca DS1) ve DS2 Tahmini
classes = 1:5;
n_train = numel(y_ds1);
obs_w   = ones(n_train, 1);

for c = classes
    idx_c = (y_ds1 == c);
    cnt_c = sum(idx_c);
    if cnt_c > 0
        obs_w(idx_c) = n_train / (numel(classes) * cnt_c);
    end
end

model = fitcdiscr(X_ds1, y_ds1, ...
    'DiscrimType', 'linear', ...
    'ClassNames', classes, ...
    'Weights', obs_w, ...
    'FillCoeffs', 'off');

[yPred_raw, score_mat] = predict(model, X_ds2);

v_col = find(model.ClassNames == 3, 1);
n     = size(X_ds2, 1);
yPred = reshape(double(yPred_raw), 1, n);
score = reshape(double(score_mat(:, v_col)), 1, n);

save(fullfile(results_dir, 'tahmin.mat'), 'yPred', 'score');
fprintf('tahmin.mat (agirlikli LDA) kaydedildi -> yPred: 1x%d, score: 1x%d\n', n, n);

%% Yerel Fonksiyonlar
function [X, y] = extract_features(mitdb_dir, rec_ids)
X = []; y = [];
pre = round(0.25 * 360);
post = round(0.40 * 360);
old_dir = cd(mitdb_dir);
cleanup = onCleanup(@() cd(old_dir));

for k = 1:numel(rec_ids)
    rec = num2str(rec_ids(k));
    if ~isfile([rec '.hea']) || ~isfile([rec '.atr']), continue; end

    [sig, fs, ~] = rdsamp(rec, 1);
    [ann, ann_type] = rdann(rec, 'atr');
    sig = double(sig(:));

    codes = map_aami(ann_type);
    keep = codes > 0;
    ann = ann(keep); codes = codes(keep);

    rr = [0.8; diff(ann) / fs];
    for m = 1:numel(ann)
        i1 = round(ann(m)) - pre;
        i2 = round(ann(m)) + post;
        if i1 < 1 || i2 > numel(sig), continue; end
        w = sig(i1:i2);
        X(end+1, :) = [max(w), min(w), mean(w), std(w), rms(w), max(w)-min(w), rr(m)]; %#ok<AGROW>
        y(end+1, 1) = codes(m); %#ok<AGROW>
    end
end
end

function c_num = map_aami(ann_type)
c_num = zeros(numel(ann_type), 1);
for i = 1:numel(ann_type)
    ch = ann_type(i);
    if ismember(ch, ['N','L','R','e','j']),     c_num(i) = 1;
    elseif ismember(ch, ['A','a','J','S']), c_num(i) = 2;
    elseif ismember(ch, ['V','E']),         c_num(i) = 3;
    elseif ch == 'F',                        c_num(i) = 4;
    elseif ismember(ch, ['/','f','Q']),     c_num(i) = 5;
    end
end
end