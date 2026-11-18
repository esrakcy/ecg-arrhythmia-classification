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

% --- Keep only beat annotations (drop rhythm labels such as '+')
beat_codes = 'NLRejAaJSVEFQ/f';
is_beat    = ismember(anntype, beat_codes);

fprintf('Total annotations: %d, beats: %d\n', numel(ann), sum(is_beat));
disp('Non-beat annotation types:');
disp(unique(anntype(~is_beat))');

r_peaks = ann(is_beat);

% --- Plot
figure;
plot(tm, sig); hold on
plot(tm(r_peaks), sig(r_peaks), 'ro')
xlabel('Time (s)'); ylabel('Amplitude (mV)');
title(['Record ' record_id ' - MLII (raw)'])

% --- Save figure
exportgraphics(gcf, fullfile(results_dir, ['record' record_id '_raw.png']));

% --- Check alignment: distance from each label to the local maximum
win    = 5;                              % +/- 5 samples (~14 ms)
offset = nan(size(r_peaks));
for k = 1:numel(r_peaks)
    idx = r_peaks(k);
    if idx - win < 1 || idx + win > numel(sig)
        continue                         % skip beats too close to the edges
    end
    seg = sig(idx-win : idx+win);
    [~, i] = max(seg);
    offset(k) = i - (win + 1);
end

disp('Offset of each beat (samples):');
disp(offset');