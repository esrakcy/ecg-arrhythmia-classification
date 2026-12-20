function out = step4_visuals_and_importance(ds1_path, ds2_path)
% STEP4_VISUALS_AND_IMPORTANCE  Part 3 analysis figures for the presentation.
%
%   STEP4_VISUALS_AND_IMPORTANCE() reads results/features/DS1_train_features.mat
%   (and DS2_test_features.mat) and saves to results/figures/:
%     fig1_feature_importance.png - top-15 features by MRMR ranking on DS1
%     fig2_rr_distribution.png    - rr_prev distribution per AAMI class
%     fig3_mean_morphologies.png  - mean beat waveform per AAMI class,
%                                   from records 100, 208 and 223
%   The beat waveforms are cut from the filtered MLII signal of Part 1
%   (data/processed/<rec>.mat, ecg_filt in mV).

    root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    feat_dir = fullfile(root, 'results', 'features');
    if nargin < 1 || isempty(ds1_path), ds1_path = fullfile(feat_dir, 'DS1_train_features.mat'); end
    if nargin < 2 || isempty(ds2_path), ds2_path = fullfile(feat_dir, 'DS2_test_features.mat'); end
    fig_dir = fullfile(root, 'results', 'figures');
    if ~isfolder(fig_dir), mkdir(fig_dir); end

    S1 = load(ds1_path, 'DS1_raw', 'DS1_norm');
    S2 = load(ds2_path, 'DS2_raw');
    DS1_raw = S1.DS1_raw;
    DS1_norm = S1.DS1_norm;

    % ---------------------------------------------------------------------
    % 1. Feature importance (MRMR) on the normalised DS1 features
    % ---------------------------------------------------------------------
    X_train = DS1_norm(:, 4:end);
    Y_train = DS1_norm.label_aami;
    [idx, scores] = fscmrmr(X_train, Y_train);
    feature_names = X_train.Properties.VariableNames;

    top_n = min(15, numel(idx));
    f1 = figure('Name', 'Feature Importance', 'NumberTitle', 'off', ...
                'Color', 'w', 'Position', [100, 100, 800, 500]);
    if isprop(f1, 'Theme'), f1.Theme = 'light'; end   % R2025a+: ignore dark desktop theme
    bar(scores(idx(1:top_n)), 'FaceColor', [0.15 0.45 0.75]);
    xticks(1:top_n);
    xticklabels(strrep(feature_names(idx(1:top_n)), '_', '\_'));
    xtickangle(45);
    grid on;
    title(sprintf('Top %d Most Important Features (MRMR Ranking on DS1)', top_n));
    ylabel('Importance Score');
    xlabel('Extracted Features');
    exportgraphics(f1, fullfile(fig_dir, 'fig1_feature_importance.png'), 'Resolution', 150);

    % ---------------------------------------------------------------------
    % 2. Previous RR interval per AAMI class (boxplot, outliers hidden)
    % ---------------------------------------------------------------------
    f2 = figure('Name', 'RR Interval Distribution', 'NumberTitle', 'off', ...
                'Color', 'w', 'Position', [150, 150, 700, 450]);
    if isprop(f2, 'Theme'), f2.Theme = 'light'; end
    boxplot(DS1_raw.rr_prev, DS1_raw.label_aami, 'Symbol', '');
    ylim([0.2 1.6]);   % physiological range
    grid on;
    title('Previous RR Interval (rr\_prev) Distribution by AAMI Class (DS1)');
    xlabel('AAMI Heartbeat Class');
    ylabel('Previous RR Interval (s)');
    exportgraphics(f2, fullfile(fig_dir, 'fig2_rr_distribution.png'), 'Resolution', 150);

    % ---------------------------------------------------------------------
    % 3. Mean beat morphology per class (records rich in N, S, V, F beats)
    % ---------------------------------------------------------------------
    sample_recs = {'100', '208', '223'};
    all_raw = [DS1_raw; S2.DS2_raw];
    fs = 360;
    pre_s = round(0.250 * fs);
    post_s = round(0.400 * fs);
    classes = {'N', 'S', 'V', 'F'};
    names = {'N (Normal)', 'S (Supraventricular)', 'V (Ventricular)', 'F (Fusion)'};
    colors = {'b', 'g', 'r', 'm'};
    max_beats = 500;   % per class, to keep the average fast
    beats = repmat({zeros(0, pre_s + post_s + 1)}, 1, numel(classes));

    for k = 1:numel(sample_recs)
        rec = sample_recs{k};
        proc_file = fullfile(root, 'data', 'processed', [rec '.mat']);
        if ~isfile(proc_file), continue; end
        P = load(proc_file, 'ecg_filt');
        sig = P.ecg_filt(:);

        rows = all_raw(strcmp(all_raw.record_id, rec), :);
        for i = 1:height(rows)
            c = find(strcmp(classes, char(rows.label_aami(i))));
            if isempty(c) || size(beats{c}, 1) >= max_beats, continue; end
            r = rows.r_index(i);
            beats{c}(end+1, :) = sig(r - pre_s : r + post_s)';
        end
    end

    t_ms = (-pre_s : post_s) / fs * 1000;
    f3 = figure('Name', 'Mean Beat Morphologies', 'NumberTitle', 'off', ...
                'Color', 'w', 'Position', [200, 200, 800, 480]);
    if isprop(f3, 'Theme'), f3.Theme = 'light'; end
    hold on;
    shown = {};
    for c = 1:numel(classes)
        if isempty(beats{c}), continue; end
        plot(t_ms, mean(beats{c}, 1), colors{c}, 'LineWidth', 2);
        shown{end+1} = sprintf('%s, n = %d', names{c}, size(beats{c}, 1)); %#ok<AGROW>
    end
    if ~isempty(shown), legend(shown, 'Location', 'best'); end
    grid on;
    title('Average Heartbeat Waveform by AAMI Class (records 100, 208, 223)');
    xlabel('Time Relative to R-Peak (ms)');
    ylabel('Amplitude (mV)');
    exportgraphics(f3, fullfile(fig_dir, 'fig3_mean_morphologies.png'), 'Resolution', 150);

    out = struct('mrmr_rank', {feature_names(idx)}, 'mrmr_scores', scores(idx), ...
                 'fig_dir', fig_dir);
end
