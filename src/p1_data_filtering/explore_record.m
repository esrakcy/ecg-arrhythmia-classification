% explore_record.m
% First look at an MIT-BIH record: load 10 s of the MLII lead,
% plot it with the reference R-peak annotations, and save the figure.

clear; close all;

% --- Paths (relative to the repo, so it works on every team member's PC)
repo_root   = fileparts(fileparts(fileparts(mfilename('fullpath'))));
data_dir    = fullfile(repo_root, 'data', 'mitdb');
results_dir = fullfile(repo_root, 'results');

% --- Settings
record_id = '100';
n_samples = 3600;          % 10 s at 360 Hz

% --- Load signal and annotations
old_dir = cd(data_dir);
[sig, fs, tm]  = rdsamp(record_id, 1, n_samples);
[ann, anntype] = rdann(record_id, 'atr', [], n_samples);
cd(old_dir);

% --- Plot
figure;
plot(tm, sig); hold on
plot(tm(ann), sig(ann), 'ro')
xlabel('Time (s)'); ylabel('Amplitude (mV)');
title(['Record ' record_id ' - MLII (raw)'])

% --- Save figure
exportgraphics(gcf, fullfile(results_dir, ['record' record_id '_raw.png']));