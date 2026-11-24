% filter_design.m
% Look at the spectrum of the raw ECG to see which noise is present,
% then design and test the filters that remove it.

%% Setup
clear; close all;

% Find the repo root: walk up from the current folder until a .git folder is found
repo_root = pwd;
while ~isfolder(fullfile(repo_root, '.git'))
    parent = fileparts(repo_root);
    if strcmp(parent, repo_root)
        error('Run this script from inside the project folder.');
    end
    repo_root = parent;
end
data_dir    = fullfile(repo_root, 'data', 'mitdb');
results_dir = fullfile(repo_root, 'results');

record_id = '105';
n_samples = 360 * 60;          % 60 s at 360 Hz

old_dir = cd(data_dir);
[sig, fs, tm] = rdsamp(record_id, 1, n_samples);
cd(old_dir);

%% Spectrum of the raw signal
N = numel(sig);
X = fft(sig - mean(sig));
P = abs(X(1:floor(N/2)+1)).^2 / N;     % one-sided power
f = (0:floor(N/2))' * fs / N;          % frequency axis (Hz)

figure;
semilogy(f, P)
ylim([1e-8 1e2])
xlabel('Frequency (Hz)'); ylabel('Power');
title(['Record ' record_id ' - raw spectrum (60 s)'])
xlim([0 fs/2]); grid on
exportgraphics(gcf, fullfile(results_dir, ['record' record_id '_raw_spectrum.png']));
%% Filter design
hp = designfilt('highpassiir', 'FilterOrder', 4, ...
    'HalfPowerFrequency', 0.5, 'SampleRate', fs);
lp = designfilt('lowpassiir', 'FilterOrder', 4, ...
    'HalfPowerFrequency', 40, 'SampleRate', fs);

% Frequency response of each filter
[h_hp, f_hp] = freqz(hp, 8192, fs);
[h_lp, f_lp] = freqz(lp, 8192, fs);

figure;
subplot(2,1,1)
semilogx(f_hp, 20*log10(abs(h_hp))); hold on
semilogx(f_lp, 20*log10(abs(h_lp)))
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');
legend('High-pass 0.5 Hz', 'Low-pass 40 Hz', 'Location', 'southwest');
grid on; ylim([-80 5]); xlim([0.05 fs/2])
title('Filter magnitude response')

subplot(2,1,2)
semilogx(f_hp, unwrap(angle(h_hp))*180/pi); hold on
semilogx(f_lp, unwrap(angle(h_lp))*180/pi)
xlabel('Frequency (Hz)'); ylabel('Phase (deg)');
legend('High-pass 0.5 Hz', 'Low-pass 40 Hz', 'Location', 'southwest');
grid on; xlim([0.05 fs/2])
title('Filter phase response')

exportgraphics(gcf, fullfile(results_dir, 'filter_response.png'));

%% Apply the filters: one-pass vs zero-phase
sig_filter   = filter(lp, filter(hp, sig));        % one pass (causal)
sig_filtfilt = filtfilt(lp, filtfilt(hp, sig));    % forward + backward (zero phase)

figure;
subplot(2,1,1)
plot(tm, sig); hold on
plot(tm, sig_filter)
plot(tm, sig_filtfilt)
xlim([0 10]); grid on
xlabel('Time (s)'); ylabel('Amplitude (mV)');
legend('Raw', 'filter (one pass)', 'filtfilt (zero phase)', 'Location', 'best');
title(['Record ' record_id ' - raw vs filtered (10 s)'])

subplot(2,1,2)
plot(tm, sig); hold on
plot(tm, sig_filter)
plot(tm, sig_filtfilt)
xlim([2 3.5]); grid on
xlabel('Time (s)'); ylabel('Amplitude (mV)');
title('Zoom: shape and timing of single beats')

exportgraphics(gcf, fullfile(results_dir, ['record' record_id '_filter_comparison.png']));

%% Spectrum after filtering (decide whether a 60 Hz notch is needed)
Xf = fft(sig_filtfilt - mean(sig_filtfilt));
Pf = abs(Xf(1:floor(N/2)+1)).^2 / N;

figure;
semilogy(f, P); hold on
semilogy(f, Pf)
ylim([1e-10 1e2]); xlim([0 fs/2]); grid on
xlabel('Frequency (Hz)'); ylabel('Power');
legend('Raw', 'Filtered (filtfilt)', 'Location', 'northeast');
title(['Record ' record_id ' - spectrum before and after filtering'])

exportgraphics(gcf, fullfile(results_dir, ['record' record_id '_spectrum_before_after.png']));

%% Check that the reusable function gives the same result
sig_func = ecg_filter(sig, fs);
fprintf('Max difference between ecg_filter and filter_design: %g\n', ...
    max(abs(sig_func - sig_filtfilt)));