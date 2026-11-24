clc; clear; close all;

% =========================================================================
% STEP 4: CLASS WAVEFORMS, RR DISTRIBUTION & FEATURE IMPORTANCE ANALYSIS
% =========================================================================

% Load extracted features from Step 3
load('DS1_train_features.mat', 'DS1_raw', 'DS1_norm');

% -------------------------------------------------------------------------
% 1. Feature Importance Analysis (MRMR Algorithm)
% -------------------------------------------------------------------------
X_train = DS1_norm(:, 4:end); % All 30 normalized features
Y_train = DS1_raw.label_aami; % Class labels (N, S, V, F)

[idx, scores] = fscmrmr(X_train, Y_train);
feature_names = X_train.Properties.VariableNames;

% Plot Top 15 Most Important Features
top_n = 15;
figure('Name', 'Feature Importance', 'NumberTitle', 'off', 'Position', [100, 100, 800, 500]);
bar(scores(idx(1:top_n)), 'FaceColor', [0.15 0.45 0.75]);
xticks(1:top_n);
xticklabels(strrep(feature_names(idx(1:top_n)), '_', '\_'));
xtickangle(45);
grid on;
title('Top 15 Most Important Features (MRMR Ranking on DS1)');
ylabel('Importance Score');
xlabel('Extracted Features');
saveas(gcf, 'fig1_feature_importance.png');

% -------------------------------------------------------------------------
% 2. RR-Interval Distribution Across AAMI Classes (Boxplot)
% -------------------------------------------------------------------------
figure('Name', 'RR Interval Distribution', 'NumberTitle', 'off', 'Position', [150, 150, 700, 450]);
boxplot(DS1_raw.rr_prev, DS1_raw.label_aami, 'Symbol', '');
ylim([0.2 1.6]); % Focus on physiological range (0.2s - 1.6s)
grid on;
title('Previous RR-Interval (rr\_prev) Distribution by AAMI Class');
xlabel('AAMI Heartbeat Class');
ylabel('Previous RR Interval (seconds)');
saveas(gcf, 'fig2_rr_distribution.png');

% -------------------------------------------------------------------------
% 3. Mean Beat Morphology per AAMI Class (Computed on Representative Records)
% -------------------------------------------------------------------------
% Use sample records containing rich N, S, V, F beats (e.g., 100, 208, 223)
sample_recs = {'100', '208', '223'};
fs = 360;
pre_s = round(0.250 * fs);
post_s = round(0.400 * fs);
[b, a] = butter(4, [0.5 40] / (fs/2), 'bandpass');

beats_N = []; beats_S = []; beats_V = []; beats_F = [];

for k = 1:length(sample_recs)
    rec = sample_recs{k};
    if ~isfile([rec, '.dat']), continue; end
    
    % Filter signal
    fid = fopen([rec, '.dat'], 'r');
    A = fread(fid, [3, Inf], 'uint8')';
    fclose(fid);
    raw_sig = bitshift(bitand(A(:,2), 15), 8) + A(:,1) - bitshift(bitand(A(:,2), 8), 9);
    filt_sig = filtfilt(b, a, raw_sig);
    
    % Filter rows for this record from DS1/DS2
    rows = DS1_raw(strcmp(DS1_raw.record_id, rec), :);
    if isempty(rows)
        load('DS2_test_features.mat', 'DS2_raw');
        rows = DS2_raw(strcmp(DS2_raw.record_id, rec), :);
    end
    
    for i = 1:height(rows)
        r = rows.r_index(i);
        lbl = char(rows.label_aami(i));
        win = filt_sig(r - pre_s : r + post_s)';
        if strcmp(lbl, 'N') && size(beats_N, 1) < 500, beats_N(end+1, :) = win;
        elseif strcmp(lbl, 'S') && size(beats_S, 1) < 500, beats_S(end+1, :) = win;
        elseif strcmp(lbl, 'V') && size(beats_V, 1) < 500, beats_V(end+1, :) = win;
        elseif strcmp(lbl, 'F') && size(beats_F, 1) < 500, beats_F(end+1, :) = win;
        end
    end
end

t_ms = (-pre_s : post_s) / fs * 1000;
figure('Name', 'Mean Beat Morphologies', 'NumberTitle', 'off', 'Position', [200, 200, 800, 480]);
plot(t_ms, mean(beats_N, 1), 'b', 'LineWidth', 2); hold on;
plot(t_ms, mean(beats_S, 1), 'g', 'LineWidth', 2);
plot(t_ms, mean(beats_V, 1), 'r', 'LineWidth', 2);
if ~isempty(beats_F)
    plot(t_ms, mean(beats_F, 1), 'm', 'LineWidth', 2);
    legend({'N (Normal)', 'S (Supraventricular)', 'V (Ventricular)', 'F (Fusion)'});
else
    legend({'N (Normal)', 'S (Supraventricular)', 'V (Ventricular)'});
end
grid on;
title('Average Heartbeat Waveform Morphology by AAMI Class');
xlabel('Time Relative to R-Peak (ms)');
ylabel('Amplitude');
saveas(gcf, 'fig3_mean_morphologies.png');

fprintf('Success! All 3 presentation figures saved as PNG files in your folder.\n');