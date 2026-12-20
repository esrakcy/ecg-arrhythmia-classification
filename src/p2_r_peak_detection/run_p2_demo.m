function res = run_p2_demo(record_id, opts)
% RUN_P2_DEMO  Show every Pan-Tompkins stage on one record (for the slides).
%
%   res = RUN_P2_DEMO('100') plots, for a short window of the MLII lead:
%     raw ECG -> 5-15 Hz band-pass -> derivative -> squaring ->
%     150 ms moving-window integration, with the detected R-peaks.
%
%   res = RUN_P2_DEMO(record_id, opts) with optional fields:
%     window_sec   - [t_start t_end] in seconds    (default [0 5])
%     plot_stages  - draw the figure               (default true)
%     save_figures - save results/figures/p2_record<id>_stages.png
%                                                  (default false)
%
%   res contains the detected peaks and the intermediate signals (info)
%   returned by pan_tompkins_detector.

    if nargin < 1 || isempty(record_id), record_id = '100'; end
    if nargin < 2 || ~isstruct(opts), opts = struct(); end
    opts = apply_defaults(opts);
    record_id = char(string(record_id));

    root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    proc_file = fullfile(root, 'data', 'processed', [record_id '.mat']);
    if ~isfile(proc_file)
        error('Missing %s. Run src/p1_data_filtering/prepare_data.m first.', proc_file);
    end
    S = load(proc_file, 'fs', 'ecg_raw');

    [detected, info] = pan_tompkins_detector(S.ecg_raw, S.fs);
    res = struct('record_id', record_id, 'fs', S.fs, ...
                 'detected', detected(:), 'info', info);

    if ~(opts.plot_stages || opts.save_figures), return; end

    t = (0:numel(S.ecg_raw) - 1)' / S.fs;
    win = opts.window_sec;
    d = detected(t(detected) >= win(1) & t(detected) <= win(2));

    stages = {S.ecg_raw,           'Raw MLII ECG (mV)'; ...
              info.filtered_ecg,   'Band-pass 5-15 Hz'; ...
              info.derivative_ecg, 'Five-point derivative'; ...
              info.squared_ecg,    'Squaring'; ...
              info.integrated_ecg, 'Moving-window integration (150 ms)'};

    f = figure('Name', ['Pan-Tompkins stages - record ' record_id], 'Color', 'w', ...
               'Position', [100 100 900 800]);
    if isprop(f, 'Theme'), f.Theme = 'light'; end   % R2025a+: ignore dark desktop theme
    tl = tiledlayout(f, size(stages, 1), 1, 'TileSpacing', 'compact');
    for k = 1:size(stages, 1)
        ax = nexttile(tl);
        x = stages{k, 1};
        plot(ax, t, x, 'Color', [0.15 0.35 0.6]); hold(ax, 'on');
        if k <= 2
            % R-peaks are located on the band-passed signal; show them on
            % the raw and band-passed traces
            plot(ax, t(d), x(d), 'ro', 'MarkerSize', 6, 'LineWidth', 1.2);
        end
        xlim(ax, win); grid(ax, 'on');
        title(ax, stages{k, 2});
    end
    xlabel(ax, 'Time (s)');
    title(tl, sprintf('Pan-Tompkins processing stages - record %s', record_id));

    if opts.save_figures
        fig_dir = fullfile(root, 'results', 'figures');
        if ~isfolder(fig_dir), mkdir(fig_dir); end
        exportgraphics(f, fullfile(fig_dir, ['p2_record' record_id '_stages.png']), ...
            'Resolution', 150);
    end
end

function opts = apply_defaults(opts)
    defaults = struct('window_sec', [0 5], 'plot_stages', true, 'save_figures', false);
    fns = fieldnames(defaults);
    for k = 1:numel(fns)
        f = fns{k};
        if ~isfield(opts, f) || isempty(opts.(f))
            opts.(f) = defaults.(f);
        end
    end
end
