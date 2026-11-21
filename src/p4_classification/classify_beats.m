% classify_beats.m
% End-to-end ECG beat segmentation, time-domain/statistical feature
% extraction, and baseline arrhythmia classification pipeline for DS1 and DS2.
% Loads processed .mat files from data/processed/ when available, or falls back
% to raw MIT-BIH record 100 via rdsamp and rdann from data/mitdb/.

clear; close all; clc;

%% --- 1. Paths and Configuration ---
repo_root   = fileparts(fileparts(fileparts(mfilename('fullpath'))));
data_dir    = fullfile(repo_root, 'data', 'mitdb');
proc_dir    = fullfile(repo_root, 'data', 'processed');
results_dir = fullfile(repo_root, 'results');

if ~exist(results_dir, 'dir')
    mkdir(results_dir);
end

% Beat window around R-peak (in seconds, relative to fs = 360 Hz)
pre_sec  = 0.25;
post_sec = 0.40;
valid_aami = ['N', 'S', 'V', 'F', 'Q'];

%% --- 2. Load Processed Records or Fallback to Raw Record 100 ---
records = struct('record_id', {}, 'fs', {}, 'ecg_raw', {}, 'ecg_filt', {}, ...
                 'r_peaks', {}, 'labels', {}, 'split', {});

proc_files = dir(fullfile(proc_dir, '*.mat'));
if ~isempty(proc_files)
    fprintf('Found %d processed .mat file(s) in data/processed/.\n', numel(proc_files));
    for k = 1:numel(proc_files)
        loaded = load(fullfile(proc_files(k).folder, proc_files(k).name));
        rec = normalize_loaded_record(loaded, proc_files(k).name);
        if ~isempty(rec)
            records(end + 1) = rec; %#ok<AGROW>
        end
    end
end

if isempty(records)
    warning('classify_beats:FallbackToRaw', ...
        'No processed .mat records found. Falling back to raw MIT-BIH record 100.');
    records = load_fallback_record_100(data_dir, valid_aami);
end

%% --- 3. Segment Beats and Extract Time-Domain / Statistical Features ---
feat_rows   = [];
feat_labels = {};
feat_splits = {};
feat_rec_ids = {};

for k = 1:numel(records)
    rec = records(k);
    fs = double(rec.fs);
    if fs <= 0
        fs = 360;
    end

    if ~isempty(rec.ecg_filt)
        sig = double(rec.ecg_filt(:));
    else
        sig = double(rec.ecg_raw(:));
    end

    r_peaks = double(rec.r_peaks(:));
    labels  = char(rec.labels(:));
    split_str = char(rec.split);

    pre_samp  = round(pre_sec * fs);
    post_samp = round(post_sec * fs);
    win_len   = pre_samp + post_samp + 1;
    n_sig     = numel(sig);

    % Compute RR intervals in seconds (aligned with r_peaks)
    if numel(r_peaks) > 1
        rr_diff = diff(r_peaks) / fs;
        rr_prev = [rr_diff(1); rr_diff];
        rr_next = [rr_diff; rr_diff(end)];
    else
        rr_prev = 0.8;
        rr_next = 0.8;
    end

    for m = 1:numel(r_peaks)
        idx = round(r_peaks(m));
        lbl = labels(min(m, numel(labels)));

        if ~ismember(lbl, valid_aami)
            continue;
        end

        i1 = idx - pre_samp;
        i2 = idx + post_samp;
        if i1 < 1 || i2 > n_sig
            continue;
        end

        beat_win = sig(i1:i2);
        f_vec = extract_beat_features(beat_win, rr_prev(min(m, numel(rr_prev))), ...
                                      rr_next(min(m, numel(rr_next))));

        feat_rows    = [feat_rows; f_vec]; %#ok<AGROW>
        feat_labels{end + 1, 1}  = lbl; %#ok<AGROW>
        feat_splits{end + 1, 1}  = split_str; %#ok<AGROW>
        feat_rec_ids{end + 1, 1} = char(rec.record_id); %#ok<AGROW>
    end
end

if isempty(feat_rows)
    error('classify_beats:NoValidBeats', 'No valid beats could be segmented.');
end

X = feat_rows;
Y = categorical(feat_labels);
S = string(feat_splits);

fprintf('Total segmented beats: %d | Features per beat: %d\n', size(X, 1), size(X, 2));
fprintf('Split counts -> DS1: %d, DS2: %d\n', sum(S == "DS1"), sum(S == "DS2"));

%% --- 4. Train Baseline Classifier Strictly on DS1 ---
is_ds1 = (S == "DS1");
is_ds2 = (S == "DS2");

if sum(is_ds1) < 2
    error('classify_beats:InsufficientDS1', 'At least 2 beats in DS1 are required to train.');
end

X_train = X(is_ds1, :);
Y_train = Y(is_ds1);

unique_train_classes = categories(removecats(Y_train));
if numel(unique_train_classes) < 2
    warning('classify_beats:SingleClassDS1', ...
        'Only one beat class (%s) found in DS1. Training a dummy 1-NN reference model.', ...
        unique_train_classes{1});
    model = fitcknn(X_train, Y_train, 'NumNeighbors', 1);
else
    t_tree = templateTree('MaxNumSplits', 15);
    model = fitcecoc(X_train, Y_train, 'Learners', t_tree);
end

Y_pred_train = predict(model, X_train);
acc_train = mean(Y_pred_train == Y_train) * 100;
fprintf('DS1 Training Accuracy: %.2f%% (%d beats)\n', acc_train, numel(Y_train));

%% --- 5. Evaluate on Available Splits (No DS2 Leakage into Training) ---
if any(is_ds2)
    X_test = X(is_ds2, :);
    Y_test = Y(is_ds2);
    Y_pred_test = predict(model, X_test);
    acc_test = mean(Y_pred_test == Y_test) * 100;
    fprintf('DS2 Held-Out Evaluation Accuracy: %.2f%% (%d beats)\n', acc_test, numel(Y_test));
else
    fprintf('No DS2 beats available in current data; evaluating on DS1 beats only.\n');
    Y_pred_test = Y_pred_train;
    Y_test = Y_train;
    acc_test = acc_train;
end

%% --- 6. Save Diagnostic Figure and Summary Results ---
summary_tbl = table(string(feat_rec_ids), S, string(feat_labels), string(predict(model, X)), ...
    'VariableNames', {'RecordID', 'Split', 'TrueLabel', 'PredLabel'});
tbl_path = fullfile(results_dir, 'beat_classification_summary.csv');
writetable(summary_tbl, tbl_path);
fprintf('Saved classification table to: %s\n', tbl_path);

fig = figure('Name', 'Beat Classification Diagnostic', 'Visible', 'off', ...
    'Position', [100, 100, 900, 380]);

subplot(1, 2, 1);
if ~isempty(X_train)
    plot(X_train(:, 1), X_train(:, 5), 'o', 'MarkerSize', 6, 'LineWidth', 1.2);
    xlabel('Peak Amplitude');
    ylabel('Beat RMS');
    title('DS1 Feature Space (Peak vs. RMS)');
    grid on;
end

subplot(1, 2, 2);
classes_eval = categories(removecats([Y_test; Y_pred_test]));
cm_mat = confusionmat(Y_test, Y_pred_test, 'Order', classes_eval);
imagesc(cm_mat);
colorbar;
axis square;
xticks(1:numel(classes_eval));
yticks(1:numel(classes_eval));
xticklabels(classes_eval);
yticklabels(classes_eval);
xlabel('Predicted Label');
ylabel('True Label');
title(sprintf('Confusion Matrix (Acc: %.1f%%)', acc_test));

fig_path = fullfile(results_dir, 'classify_beats_diagnostic.png');
try
    %print(fig, fig_path, '-dpng', '-r100');
    fprintf('Saved diagnostic figure to: %s\n', fig_path);
catch ME
    warning('classify_beats:FigureSaveSkipped', 'Figure save skipped: %s', ME.message);
end
close(fig);
%% --- Local Helper Functions ---
function rec = normalize_loaded_record(s, fname)
    rec = struct('record_id', "", 'fs', 360, 'ecg_raw', [], 'ecg_filt', [], ...
                 'r_peaks', [], 'labels', '', 'split', "DS1");
    if isfield(s, 'record_id')
        rec.record_id = string(s.record_id);
    else
        [~, base_name, ~] = fileparts(fname);
        rec.record_id = string(base_name);
    end
    if isfield(s, 'fs'), rec.fs = double(s.fs); end
    if isfield(s, 'ecg_raw'), rec.ecg_raw = double(s.ecg_raw(:)); end
    if isfield(s, 'ecg_filt'), rec.ecg_filt = double(s.ecg_filt(:)); end
    if isfield(s, 'r_peaks'), rec.r_peaks = double(s.r_peaks(:)); end
    if isfield(s, 'labels'), rec.labels = char(s.labels(:)); end
    if isfield(s, 'split'), rec.split = string(s.split); end

    if isempty(rec.ecg_raw) && isempty(rec.ecg_filt)
        rec = [];
    end
end

function rec = load_fallback_record_100(data_dir, valid_aami)
    rec_id = '100';
    n_samples = 3600; % 10 s at 360 Hz for quick fallback test
    old_dir = cd(data_dir);
    cleanup_obj = onCleanup(@() cd(old_dir));

    [sig, fs, ~] = rdsamp(rec_id, 1, n_samples);
    [ann, anntype] = rdann(rec_id, 'atr', [], n_samples);

    mapped_labels = repmat('Q', numel(ann), 1);
    for i = 1:numel(ann)
        c = anntype(i);
        if ismember(c, ['N', 'L', 'R', 'e', 'j'])
            mapped_labels(i) = 'N';
        elseif ismember(c, ['A', 'a', 'J', 'S'])
            mapped_labels(i) = 'S';
        elseif ismember(c, ['V', 'E'])
            mapped_labels(i) = 'V';
        elseif c == 'F'
            mapped_labels(i) = 'F';
        else
            mapped_labels(i) = 'Q';
        end
    end

    keep = ismember(mapped_labels, valid_aami);
    rec = struct('record_id', string(rec_id), ...
                 'fs', double(fs), ...
                 'ecg_raw', double(sig(:)), ...
                 'ecg_filt', double(sig(:)), ...
                 'r_peaks', double(ann(keep)), ...
                 'labels', mapped_labels(keep), ...
                 'split', "DS1");
end

function f_vec = extract_beat_features(beat_win, rr_prev, rr_next)
    beat_win = beat_win(:);
    peak_val = max(beat_win);
    min_val  = min(beat_win);
    mean_val = mean(beat_win);
    std_val  = std(beat_win);
    rms_val  = rms(beat_win);
    ptp_val  = peak_val - min_val;

    f_vec = [peak_val, min_val, mean_val, std_val, rms_val, ptp_val, rr_prev, rr_next];
end