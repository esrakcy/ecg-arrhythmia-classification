function out = run_full_dataset_pipeline(opts)
if nargin < 1 || ~isstruct(opts), opts = struct(); end
opts = apply_defaults(opts);

root     = find_project_root(pwd);
p1_dir   = fullfile(root, 'src', 'p1_data_filtering');
p2_dir   = fullfile(root, 'src', 'p2_rpeak_detection');
data_dir = fullfile(root, 'data', 'mitdb');
proc_dir = fullfile(root, 'data', 'processed');
feat_dir = fullfile(root, 'results', 'features');

if isfolder(p1_dir), addpath(p1_dir); end
if isfolder(p2_dir), addpath(p2_dir); end
if opts.save_files && ~isfolder(feat_dir), mkdir(feat_dir); end

DS1_records = {'101','106','108','109','112','114','115','116', ...
               '118','119','122','124','201','203','205','207', ...
               '208','209','215','220','223','230'};
DS2_records = {'100','103','105','111','113','117','121','123', ...
               '200','202','210','212','213','214','219','221', ...
               '222','228','231','232','233','234'};
all_records = [DS1_records, DS2_records];
fs_expected = 360;

[b, a] = butter(4, [0.5 40] / (fs_expected / 2), 'bandpass');
pre_samples  = round(0.250 * fs_expected);
post_samples = round(0.400 * fs_expected);

[c_tmp, l_tmp] = wavedec(zeros(pre_samples + post_samples + 1, 1), 4, 'db4');
num_wav = numel(appcoef(c_tmp, l_tmp, 'db4', 4));

DS1_tables = {};
DS2_tables = {};
skipped_records = strings(0, 1);

if opts.verbose
    fprintf('Starting P3 pipeline across %d records...\n', numel(all_records));
end

for r_idx = 1:numel(all_records)
    rec_name = all_records{r_idx};
    [filtered_signal, ref_r, mit_sym, fs, ok] = load_record_data( ...
        rec_name, proc_dir, data_dir, opts.prefer_processed, b, a, fs_expected);

    if ~ok || fs ~= fs_expected
        warning('Skipping record %s (missing or mismatched Fs).', rec_name);
        skipped_records(end+1, 1) = string(rec_name); %#ok<AGROW>
        continue;
    end

    [ref_r, aami_labels] = map_aami_classes(ref_r, mit_sym);
    if strcmpi(opts.peak_source, 'detected')
        det_r = sort(double(pan_tompkins_detector(filtered_signal, fs, opts.pt_opts)));
        [beat_r, beat_labels] = align_peaks(det_r, ref_r, aami_labels, round(opts.match_tol_sec * fs));
    else
        beat_r = ref_r;
        beat_labels = aami_labels;
    end

    in_bounds = (beat_r > pre_samples) & (beat_r <= numel(filtered_signal) - post_samples);
    beat_r = beat_r(in_bounds);
    beat_labels = beat_labels(in_bounds);
    if numel(beat_r) < 3
        skipped_records(end+1, 1) = string(rec_name); %#ok<AGROW>
        continue;
    end

    rec_table = extract_record_table(rec_name, filtered_signal, beat_r, beat_labels, ...
        fs, pre_samples, post_samples, num_wav);

    if ismember(rec_name, DS1_records)
        DS1_tables{end+1} = rec_table; %#ok<AGROW>
    else
        DS2_tables{end+1} = rec_table; %#ok<AGROW>
    end

    if opts.verbose
        fprintf('Processed Record %s (%d beats)\n', rec_name, height(rec_table));
    end
end

DS1_raw = vertcat(DS1_tables{:});
DS2_raw = vertcat(DS2_tables{:});
feature_cols = 4:width(DS1_raw);

mu = mean(DS1_raw{:, feature_cols}, 1);
sigma = std(DS1_raw{:, feature_cols}, 0, 1);
sigma(sigma == 0) = 1;

DS1_norm = DS1_raw;
DS2_norm = DS2_raw;
DS1_norm{:, feature_cols} = (DS1_raw{:, feature_cols} - mu) ./ sigma;
DS2_norm{:, feature_cols} = (DS2_raw{:, feature_cols} - mu) ./ sigma;

ds1_path = fullfile(feat_dir, 'DS1_train_features.mat');
ds2_path = fullfile(feat_dir, 'DS2_test_features.mat');
if opts.save_files
    save(ds1_path, 'DS1_norm', 'DS1_raw', 'mu', 'sigma', '-v7.3');
    save(ds2_path, 'DS2_norm', 'DS2_raw', '-v7.3');
end

if opts.verbose
    fprintf('\nDS1 Beats: %d | DS2 Beats: %d\n', height(DS1_norm), height(DS2_norm));
    summary(DS1_norm.label_aami);
    summary(DS2_norm.label_aami);
end

out = struct('DS1_norm', DS1_norm, 'DS1_raw', DS1_raw, ...
             'DS2_norm', DS2_norm, 'DS2_raw', DS2_raw, ...
             'mu', mu, 'sigma', sigma, ...
             'ds1_path', string(ds1_path), 'ds2_path', string(ds2_path), ...
             'skipped_records', skipped_records);
end

function rec_table = extract_record_table(rec_name, sig, peaks, labels, fs, pre, post, num_wav)
num_beats = numel(peaks);
n_rows = num_beats - 2;
features_mat = zeros(n_rows, 9 + num_wav);
final_labels = cell(n_rows, 1);
final_r_idx  = zeros(n_rows, 1);

mean_record_rr = mean(diff(peaks) / fs);
q_half = round(0.06 * fs);

for i = 2:(num_beats - 1)
    r = peaks(i);
    win = sig(r - pre : r + post);

    rr_prev  = (peaks(i) - peaks(i-1)) / fs;
    rr_next  = (peaks(i+1) - peaks(i)) / fs;
    rr_local = mean(diff(peaks(max(1, i-10):i))) / fs;
    rr_ratio = rr_prev / max(mean_record_rr, eps);

    r_amp = sig(r);
    qrs_region = abs(win(pre - q_half : pre + q_half));
    qrs_width  = sum(qrs_region > 0.2 * abs(r_amp)) / fs * 1000;

    beat_energy = sum(win .^ 2);
    beat_skew   = skewness(win);
    beat_kurt   = kurtosis(win);

    [c, l] = wavedec(win, 4, 'db4');
    wav_coeffs = appcoef(c, l, 'db4', 4)';

    features_mat(i-1, :) = [rr_prev, rr_next, rr_local, rr_ratio, ...
                            r_amp, qrs_width, beat_energy, beat_skew, beat_kurt, wav_coeffs];
    final_labels{i-1} = labels{i};
    final_r_idx(i-1)  = r;
end

wav_names = cellstr(compose('wav_cA4_%d', 1:num_wav));
col_names = [{'rr_prev','rr_next','rr_local','rr_ratio', ...
              'r_amp','qrs_width','energy','skewness','kurtosis'}, wav_names];

feat_tbl = array2table(features_mat, 'VariableNames', col_names);
meta_tbl = table(repmat({rec_name}, height(feat_tbl), 1), final_r_idx, categorical(final_labels), ...
                 'VariableNames', {'record_id', 'r_index', 'label_aami'});
rec_table = [meta_tbl, feat_tbl];
end

function [sig, peaks, syms, fs, ok] = load_record_data(rec_name, proc_dir, data_dir, prefer_proc, b, a, fs_exp)
sig = []; peaks = []; syms = {}; fs = fs_exp; ok = false;

proc_file = fullfile(proc_dir, [rec_name '.mat']);
if prefer_proc && isfile(proc_file)
    S = load(proc_file);
    if isfield(S, 'fs') && ~isempty(S.fs), fs = double(S.fs); end
    if isfield(S, 'ecg_filt') && ~isempty(S.ecg_filt)
        sig = double(S.ecg_filt(:));
    elseif isfield(S, 'ecg_raw') && ~isempty(S.ecg_raw)
        sig = filtfilt(b, a, double(S.ecg_raw(:)));
    end
    if isfield(S, 'r_peaks'), peaks = double(S.r_peaks(:)); end
    if isfield(S, 'ann_symbols')
        syms = cellstr(string(S.ann_symbols(:)));
    elseif isfield(S, 'anntype')
        syms = strtrim(cellstr(string(S.anntype(:))));
    end
end

if isempty(sig) || isempty(peaks) || isempty(syms)
    dat_file = fullfile(data_dir, [rec_name '.dat']);
    atr_file = fullfile(data_dir, [rec_name '.atr']);
    if ~isfile(dat_file) || ~isfile(atr_file), return; end

    A = read_binary_rows(dat_file, 3);
    M1H = bitand(A(:,2), 15);
    PRL = bitshift(bitand(A(:,2), 8), 9);
    raw_signal = double(bitshift(M1H, 8) + A(:,1) - PRL);
    sig = filtfilt(b, a, raw_signal);
    [peaks, syms] = parse_atr_file(atr_file);
end

ok = ~isempty(sig) && ~isempty(peaks) && ~isempty(syms);
end

function A = read_binary_rows(file_path, ncols)
fid = fopen(file_path, 'r');
if fid < 0, A = zeros(0, ncols, 'uint8'); return; end
cleanup_obj = onCleanup(@() fclose(fid)); 
A = fread(fid, [ncols, Inf], 'uint8')';
end

function [ref_r, mit_sym] = parse_atr_file(atr_file)
raw_bytes = read_binary_rows(atr_file, 2);
code_map = containers.Map( ...
    {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 34, 38}, ...
    {'N','L','R','a','V','F','J','A','S','E','j','/','Q','e','f'});

ref_r = [];
mit_sym = {};
curr_sample = 0;
idx = 1;
n_bytes = size(raw_bytes, 1);

while idx <= n_bytes
    b1 = raw_bytes(idx, 1);
    b2 = raw_bytes(idx, 2);
    ann_code = bitshift(b2, -2);
    t_diff = bitshift(bitand(b2, 3), 8) + b1;

    if ann_code == 59
        if idx + 2 > n_bytes, break; end
        skip_val = bitshift(raw_bytes(idx+1, 2), 8) + raw_bytes(idx+1, 1);
        skip_val = bitshift(skip_val, 16) + bitshift(raw_bytes(idx+2, 2), 8) + raw_bytes(idx+2, 1);
        curr_sample = curr_sample + skip_val;
        idx = idx + 3;
        continue;
    elseif ann_code == 60 || ann_code == 61 || ann_code == 62
        idx = idx + 1;
        continue;
    elseif ann_code == 63
        idx = idx + 1 + ceil(t_diff / 2);
        continue;
    elseif ann_code == 0 && t_diff == 0
        break;
    end

    curr_sample = curr_sample + t_diff;
    if isKey(code_map, ann_code)
        ref_r(end+1, 1) = curr_sample; %#ok<AGROW>
        mit_sym{end+1, 1} = code_map(ann_code); %#ok<AGROW>
    end
    idx = idx + 1;
end
end

function [peaks, labels] = map_aami_classes(ref_r, mit_sym)
n = min(numel(ref_r), numel(mit_sym));
ref_r = ref_r(1:n);
mit_sym = mit_sym(1:n);
keep = false(n, 1);
labels = cell(n, 1);

for k = 1:n
    s = strtrim(char(mit_sym{k}));
    if ismember(s, {'N','L','R','e','j'})
        labels{k} = 'N'; keep(k) = true;
    elseif ismember(s, {'A','a','J','S'})
        labels{k} = 'S'; keep(k) = true;
    elseif ismember(s, {'V','E'})
        labels{k} = 'V'; keep(k) = true;
    elseif strcmp(s, 'F')
        labels{k} = 'F'; keep(k) = true;
    end
end
peaks = ref_r(keep);
labels = labels(keep);
end

function [aligned_p, aligned_y] = align_peaks(det_p, ref_p, ref_y, tol)
aligned_p = zeros(0, 1);
aligned_y = {};
j = 1;
for i = 1:numel(det_p)
    p = det_p(i);
    while j < numel(ref_p) && abs(ref_p(j+1) - p) <= abs(ref_p(j) - p)
        j = j + 1;
    end
    if j <= numel(ref_p) && abs(ref_p(j) - p) <= tol
        aligned_p(end+1, 1) = p; %#ok<AGROW>
        aligned_y{end+1, 1} = ref_y{j}; %#ok<AGROW>
    end
end
end

function opts = apply_defaults(opts)
defaults = struct( ...
    'prefer_processed', true, ...
    'peak_source', 'reference', ...
    'match_tol_sec', 0.150, ...
    'save_files', true, ...
    'verbose', true, ...
    'pt_opts', struct('refractory_sec', 0.30, 'search_window_sec', 0.10, ...
                      'min_distance_sec', 0.12, 'use_abs_peak', true));
for f = string(fieldnames(defaults))'
    if ~isfield(opts, f) || isempty(opts.(f))
        opts.(f) = defaults.(f);
    end
end
end

function root = find_project_root(start_dir)
root = start_dir;
while true
    if isfolder(fullfile(root, 'data', 'processed')) || ...
       isfolder(fullfile(root, 'data', 'mitdb')) || ...
       isfolder(fullfile(root, '.git'))
        return;
    end
    parent = fileparts(root);
    if strcmp(parent, root)
        error('Could not locate project root from %s.', start_dir);
    end
    root = parent;
end
end

