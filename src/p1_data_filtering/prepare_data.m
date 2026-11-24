% prepare_data.m
% Build the processed dataset used by the whole team.
% For each of the 44 MIT-BIH records (paced records excluded):
%   load the MLII lead and the beat annotations, filter the signal,
%   map beat labels to the 5 AAMI classes, and save one .mat file
%   to data/processed/. Also writes a class distribution table.

%% Setup
clear; close all;

repo_root = pwd;
while ~isfolder(fullfile(repo_root, '.git'))
    parent = fileparts(repo_root);
    if strcmp(parent, repo_root)
        error('Run this script from inside the project folder.');
    end
    repo_root = parent;
end
addpath(fullfile(repo_root, 'src', 'p1_data_filtering'));   % for ecg_filter

data_dir    = fullfile(repo_root, 'data', 'mitdb');
out_dir     = fullfile(repo_root, 'data', 'processed');
results_dir = fullfile(repo_root, 'results');
if ~isfolder(out_dir)
    mkdir(out_dir);
end

% Inter-patient split (de Chazal et al., 2004); paced records 102, 104, 107, 217 excluded
DS1 = [101 106 108 109 112 114 115 116 118 119 122 124 201 203 205 207 208 209 215 220 223 230];
DS2 = [100 103 105 111 113 117 121 123 200 202 210 212 213 214 219 221 222 228 231 232 233 234];

beat_codes = 'NLRejAaJSVEFQ/f';
aami_order = 'NSVFQ';

all_records = [DS1 DS2];
split_names = [repmat("DS1", 1, numel(DS1)) repmat("DS2", 1, numel(DS2))];
counts = zeros(numel(all_records), numel(aami_order));   % beats per record and class

%% Process every record
old_dir = cd(data_dir);
for r = 1:numel(all_records)
    rec = num2str(all_records(r));

    % Find the MLII channel from the header file (it is channel 2 in record 114)
    hea_lines = splitlines(strtrim(fileread([rec '.hea'])));
    ch = find(endsWith(strtrim(hea_lines(2:3)), 'MLII'));
    if isempty(ch)
        error('Record %s has no MLII lead.', rec);
    end

    % Load the full record and its annotations
    [ecg_raw, fs] = rdsamp(rec, ch);
    [ann, anntype] = rdann(rec, 'atr');

    % Keep beat annotations only and map them to AAMI classes
    is_beat     = ismember(anntype, beat_codes);
    r_peaks     = ann(is_beat);
    orig_labels = anntype(is_beat);
    labels      = map_to_aami(orig_labels);

    % Filter
    ecg_filt = ecg_filter(ecg_raw, fs);

    % Save
    record_id = string(rec);
    split     = split_names(r);
    save(fullfile(out_dir, [rec '.mat']), ...
        'record_id', 'fs', 'ecg_raw', 'ecg_filt', ...
        'r_peaks', 'labels', 'orig_labels', 'split');

    % Count beats per class
    for c = 1:numel(aami_order)
        counts(r, c) = sum(labels == aami_order(c));
    end
    fprintf('%s (%s): %6d beats\n', rec, split, numel(r_peaks));
end
cd(old_dir);

%% Class distribution table
is_ds1 = split_names == "DS1";
dist = array2table([sum(counts(is_ds1, :), 1); sum(counts(~is_ds1, :), 1)], ...
    'VariableNames', cellstr(aami_order'), 'RowNames', {'DS1', 'DS2'});
dist.Total = sum(dist{:, :}, 2);
disp(dist)
writetable(dist, fullfile(results_dir, 'class_distribution.csv'), 'WriteRowNames', true);

%% Local function
function aami = map_to_aami(codes)
% Map MIT-BIH beat codes to the 5 AAMI classes.
aami = repmat('Q', size(codes));              % default: Q (/, f, Q)
aami(ismember(codes, 'NLRej')) = 'N';
aami(ismember(codes, 'AaJS'))  = 'S';
aami(ismember(codes, 'VE'))    = 'V';
aami(codes == 'F')             = 'F';
end