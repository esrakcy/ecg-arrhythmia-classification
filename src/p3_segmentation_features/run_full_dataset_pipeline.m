clc; clear; close all;

% =========================================================================
% PERSON 3 FULL PIPELINE: ALL 44 MIT-BIH RECORDS (DS1 & DS2 SPLIT)
% =========================================================================

% 1. Define Inter-Patient Split (de Chazal 2004 Standard - 44 Records)
% Excludes paced records: 102, 104, 107, 217
DS1_records = {'101', '106', '108', '109', '112', '114', '115', '116', ...
               '118', '119', '122', '124', '201', '203', '205', '207', ...
               '208', '209', '215', '220', '223', '230'};

DS2_records = {'100', '103', '105', '111', '113', '117', '121', '123', ...
               '200', '202', '210', '212', '213', '214', '219', '221', ...
               '222', '228', '231', '232', '233', '234'};

all_records = [DS1_records, DS2_records];
fs = 360; % Sampling frequency (Hz)

% Design Band-Pass Filter (0.5 - 40 Hz)
[b, a] = butter(4, [0.5 40] / (fs/2), 'bandpass');

% Segmentation Window Parameters (-250 ms to +400 ms)
pre_samples = round(0.250 * fs);  % 90 samples
post_samples = round(0.400 * fs); % 144 samples

% Determine Wavelet Coefficient Length (db4, Level 4)
sample_win = zeros(pre_samples + post_samples + 1, 1);
[c_tmp, l_tmp] = wavedec(sample_win, 4, 'db4');
num_wav = length(appcoef(c_tmp, l_tmp, 'db4', 4));

% MIT-BIH Annotation Code Dictionary
code_map = containers.Map('KeyType', 'double', 'ValueType', 'char');
code_map(1) = 'N'; code_map(2) = 'L'; code_map(3) = 'R'; code_map(4) = 'a';
code_map(5) = 'V'; code_map(6) = 'F'; code_map(7) = 'J'; code_map(8) = 'A';
code_map(9) = 'S'; code_map(10) = 'E'; code_map(11) = 'j'; code_map(12) = '/';
code_map(13) = 'Q'; code_map(34) = 'e'; code_map(38) = 'f';

% Cell arrays to collect tables from each record
DS1_tables = {};
DS2_tables = {};

fprintf('Starting full dataset processing across 44 records...\n');

% 2. Loop Through All 44 Records
for r_idx = 1 : length(all_records)
    rec_name = all_records{r_idx};
    dat_file = [rec_name, '.dat'];
    atr_file = [rec_name, '.atr'];
    
    % Check if files exist in current folder
    if ~isfile(dat_file) || ~isfile(atr_file)
        warning('Files for record %s not found. Skipping...', rec_name);
        continue;
    end
    
    % --- A) Load & Filter Signal (MLII Upper Channel) ---
    fid = fopen(dat_file, 'r');
    A = fread(fid, [3, Inf], 'uint8')';
    fclose(fid);
    
    M1H = bitand(A(:,2), 15);
    PRL = bitshift(bitand(A(:,2), 8), 9);
    raw_signal = bitshift(M1H, 8) + A(:,1) - PRL;
    filtered_signal = filtfilt(b, a, raw_signal);
    
    % --- B) Read Annotations & Map to AAMI Classes ---
    fid = fopen(atr_file, 'r');
    raw_bytes = fread(fid, [2, Inf], 'uint8')';
    fclose(fid);
    
    ref_r = [];
    mit_sym = {};
    curr_sample = 0;
    idx = 1;
    
    while idx <= size(raw_bytes, 1)
        b1 = raw_bytes(idx, 1);
        b2 = raw_bytes(idx, 2);
        ann_code = bitshift(b2, -2);
        t_diff = bitshift(bitand(b2, 3), 8) + b1;
        
        if ann_code == 59
            skip_val = bitshift(raw_bytes(idx+1, 2), 8) + raw_bytes(idx+1, 1);
            skip_val = bitshift(skip_val, 16) + bitshift(raw_bytes(idx+2, 2), 8) + raw_bytes(idx+2, 1);
            curr_sample = curr_sample + skip_val;
            idx = idx + 3; continue;
        elseif ann_code == 60 || ann_code == 61 || ann_code == 62
            idx = idx + 1; continue;
        elseif ann_code == 63
            idx = idx + 1 + ceil(t_diff / 2); continue;
        elseif ann_code == 0 && t_diff == 0
            break;
        end
        
        curr_sample = curr_sample + t_diff;
        if isKey(code_map, ann_code)
            ref_r(end+1, 1) = curr_sample;
            mit_sym{end+1, 1} = code_map(ann_code);
        end
        idx = idx + 1;
    end
    
    % Map to 4 AAMI Classes (N, S, V, F)
    aami_labels = cell(size(mit_sym));
    valid_mask = true(size(mit_sym));
    for k = 1:length(mit_sym)
        s = mit_sym{k};
        if ismember(s, {'N', 'L', 'R', 'e', 'j'}), aami_labels{k} = 'N';
        elseif ismember(s, {'A', 'a', 'J', 'S'}), aami_labels{k} = 'S';
        elseif ismember(s, {'V', 'E'}), aami_labels{k} = 'V';
        elseif strcmp(s, 'F'), aami_labels{k} = 'F';
        else, valid_mask(k) = false;
        end
    end
    
    ref_r = ref_r(valid_mask);
    aami_labels = aami_labels(valid_mask);
    
    % --- C) Beat Segmentation & Feature Extraction ---
    in_bounds = (ref_r > pre_samples) & (ref_r <= length(filtered_signal) - post_samples);
    ref_r = ref_r(in_bounds);
    aami_labels = aami_labels(in_bounds);
    
    num_beats = length(ref_r);
    if num_beats < 3, continue; end
    
    mean_record_rr = mean(diff(ref_r) / fs);
    features_mat = zeros(num_beats - 2, 9 + num_wav);
    final_labels = cell(num_beats - 2, 1);
    final_r_idx = zeros(num_beats - 2, 1);
    
    for i = 2 : num_beats - 1
        r = ref_r(i);
        win = filtered_signal(r - pre_samples : r + post_samples);
        
        % RR Features
        rr_prev = (ref_r(i) - ref_r(i-1)) / fs;
        rr_next = (ref_r(i+1) - ref_r(i)) / fs;
        local_start = max(1, i - 10);
        rr_local = mean(diff(ref_r(local_start:i))) / fs;
        rr_ratio = rr_prev / mean_record_rr;
        
        % Morphological Features
        r_amp = filtered_signal(r);
        qrs_region = abs(win(pre_samples - round(0.06*fs) : pre_samples + round(0.06*fs)));
        qrs_width = sum(qrs_region > 0.2 * abs(r_amp)) / fs * 1000;
        
        % Statistical Features
        beat_energy = sum(win.^2);
        beat_skew = skewness(win);
        beat_kurt = kurtosis(win);
        
        % Wavelet Features (db4, Level 4)
        [c, l] = wavedec(win, 4, 'db4');
        wav_coeffs = appcoef(c, l, 'db4', 4)';
        
        features_mat(i-1, :) = [rr_prev, rr_next, rr_local, rr_ratio, ...
                                r_amp, qrs_width, beat_energy, beat_skew, beat_kurt, wav_coeffs];
        final_labels{i-1} = aami_labels{i};
        final_r_idx(i-1) = r;
    end
    
    % --- D) Build Record Table ---
    wav_names = arrayfun(@(x) sprintf('wav_cA4_%d', x), 1:num_wav, 'UniformOutput', false);
    col_names = [{'rr_prev', 'rr_next', 'rr_local', 'rr_ratio', ...
                  'r_amp', 'qrs_width', 'energy', 'skewness', 'kurtosis'}, wav_names];
    
    feat_tbl = array2table(features_mat, 'VariableNames', col_names);
    meta_tbl = table(repmat({rec_name}, height(feat_tbl), 1), final_r_idx, categorical(final_labels), ...
                     'VariableNames', {'record_id', 'r_index', 'label_aami'});
    
    rec_table = [meta_tbl, feat_tbl];
    
    if ismember(rec_name, DS1_records)
        DS1_tables{end+1} = rec_table;
    else
        DS2_tables{end+1} = rec_table;
    end
    
    fprintf('Processed Record %s (%d beats)\n', rec_name, height(rec_table));
end

% 3. Combine All Records & Apply Z-Score Normalization (Prevent Data Leakage)
DS1_raw = vertcat(DS1_tables{:});
DS2_raw = vertcat(DS2_tables{:});

feature_cols = 4 : width(DS1_raw); % Feature columns start from column 4

% Compute mean and std ONLY on DS1 (Training Set), then apply to both DS1 & DS2
mu = mean(DS1_raw{:, feature_cols}, 1);
sigma = std(DS1_raw{:, feature_cols}, 0, 1);
sigma(sigma == 0) = 1; % Prevent division by zero

DS1_norm = DS1_raw;
DS2_norm = DS2_raw;

DS1_norm{:, feature_cols} = (DS1_raw{:, feature_cols} - mu) ./ sigma;
DS2_norm{:, feature_cols} = (DS2_raw{:, feature_cols} - mu) ./ sigma;

% 4. Save Final Standardized Datasets for Person 4
save('DS1_train_features.mat', 'DS1_norm', 'DS1_raw', 'mu', 'sigma');
save('DS2_test_features.mat', 'DS2_norm', 'DS2_raw');

fprintf('\n========================================\n');
fprintf('ALL DONE! Full Pipeline Completed.\n');
fprintf('DS1 (Train) Total Beats: %d\n', height(DS1_norm));
fprintf('DS2 (Test)  Total Beats: %d\n', height(DS2_norm));
fprintf('DS1 Class Distribution:\n');
summary(DS1_norm.label_aami);
fprintf('DS2 Class Distribution:\n');
summary(DS2_norm.label_aami);