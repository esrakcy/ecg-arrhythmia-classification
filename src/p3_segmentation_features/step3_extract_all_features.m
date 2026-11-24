clc; clear; close all;

% =========================================================================
% STEP 3: FULL BEAT SEGMENTATION & FEATURE EXTRACTION (RECORD 100)
% =========================================================================

record_name = '100';
fs = 360; % Sampling rate (Hz)

% 1. Load & Filter ECG Signal (MLII Channel)
fid = fopen([record_name, '.dat'], 'r');
A = fread(fid, [3, Inf], 'uint8')';
fclose(fid);

M1H = bitand(A(:,2), 15);
PRL = bitshift(bitand(A(:,2), 8), 9);
raw_signal = bitshift(M1H, 8) + A(:,1) - PRL;

[b, a] = butter(4, [0.5 40] / (fs/2), 'bandpass');
filtered_signal = filtfilt(b, a, raw_signal);

% 2. Read Reference R-Peaks & Map to AAMI Classes (.atr)
fid = fopen([record_name, '.atr'], 'r');
raw_bytes = fread(fid, [2, Inf], 'uint8')';
fclose(fid);

code_map = containers.Map('KeyType', 'double', 'ValueType', 'char');
code_map(1) = 'N'; code_map(2) = 'L'; code_map(3) = 'R'; code_map(4) = 'a';
code_map(5) = 'V'; code_map(6) = 'F'; code_map(7) = 'J'; code_map(8) = 'A';
code_map(9) = 'S'; code_map(10) = 'E'; code_map(11) = 'j'; code_map(12) = '/';
code_map(13) = 'Q'; code_map(34) = 'e'; code_map(38) = 'f';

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

% 3. Segmentation & Full Feature Extraction
pre_samples = round(0.250 * fs);  % 90 samples (-250 ms)
post_samples = round(0.400 * fs); % 144 samples (+400 ms)

% Keep beats with valid window boundaries
in_bounds = (ref_r > pre_samples) & (ref_r <= length(filtered_signal) - post_samples);
ref_r = ref_r(in_bounds);
aami_labels = aami_labels(in_bounds);

num_beats = length(ref_r);
all_rr = diff(ref_r) / fs;
mean_record_rr = mean(all_rr);

% Preallocate feature storage (10 base features + 21 db4 approx coeffs = 31 features)
sample_win = zeros(pre_samples + post_samples + 1, 1);
[c_tmp, l_tmp] = wavedec(sample_win, 4, 'db4');
num_wav = length(appcoef(c_tmp, l_tmp, 'db4', 4));

features_mat = zeros(num_beats - 2, 9 + num_wav);
final_labels = cell(num_beats - 2, 1);
final_r_idx = zeros(num_beats - 2, 1);
segmented_windows = zeros(num_beats - 2, pre_samples + post_samples + 1);

for i = 2 : num_beats - 1
    r = ref_r(i);
    win = filtered_signal(r - pre_samples : r + post_samples);
    segmented_windows(i-1, :) = win;
    
    % A) RR-Interval Features
    rr_prev = (ref_r(i) - ref_r(i-1)) / fs;
    rr_next = (ref_r(i+1) - ref_r(i)) / fs;
    local_start = max(1, i - 10);
    rr_local = mean(diff(ref_r(local_start:i))) / fs;
    rr_ratio = rr_prev / mean_record_rr;
    
    % B) Morphological Features (R amplitude & QRS width)
    r_amp = filtered_signal(r);
    qrs_region = abs(win(pre_samples - round(0.06*fs) : pre_samples + round(0.06*fs)));
    qrs_width = sum(qrs_region > 0.2 * abs(r_amp)) / fs * 1000; % in ms
    
    % C) Statistical Features
    beat_energy = sum(win.^2);
    beat_skew = skewness(win);
    beat_kurt = kurtosis(win);
    
    % D) Wavelet Features (db4, Level 4 Approximation Coefficients)
    [c, l] = wavedec(win, 4, 'db4');
    wav_coeffs = appcoef(c, l, 'db4', 4)';
    
    features_mat(i-1, :) = [rr_prev, rr_next, rr_local, rr_ratio, ...
                            r_amp, qrs_width, beat_energy, beat_skew, beat_kurt, wav_coeffs];
    final_labels{i-1} = aami_labels{i};
    final_r_idx(i-1) = r;
end

% 4. Build Standardized Output Table for Person 4
wav_names = arrayfun(@(x) sprintf('wav_cA4_%d', x), 1:num_wav, 'UniformOutput', false);
col_names = [{'rr_prev', 'rr_next', 'rr_local', 'rr_ratio', ...
              'r_amp', 'qrs_width', 'energy', 'skewness', 'kurtosis'}, wav_names];

feature_table = array2table(features_mat, 'VariableNames', col_names);
meta_table = table(repmat({record_name}, height(feature_table), 1), final_r_idx, categorical(final_labels), ...
                   'VariableNames', {'record_id', 'r_index', 'label_aami'});

full_dataset_100 = [meta_table, feature_table];

% Save table and display preview
save('record100_features.mat', 'full_dataset_100', 'segmented_windows');
disp(full_dataset_100(1:5, 1:10));
fprintf('Success! Saved %d beats with %d features to record100_features.mat\n', ...
        height(full_dataset_100), width(feature_table));