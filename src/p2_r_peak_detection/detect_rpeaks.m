function res = detect_rpeaks(record_id, opts)
% DETECT_RPEAKS  Run Pan-Tompkins on one record and compare with the reference.
%
%   res = DETECT_RPEAKS('100') loads data/processed/100.mat, detects the
%   R-peaks on the MLII lead and reports TP / FP / FN / Se / PPV.
%
%   res = DETECT_RPEAKS(record_id, opts) with optional fields:
%     tolerance_sec  - matching tolerance in seconds      (default 0.150)
%     verbose        - print the result                   (default true)
%     save_csv       - write results/p2_record<id>_rpeaks.csv with the
%                      detected peak positions             (default false)
%     save_figures   - save results/figures/p2_record<id>_detection.png
%                                                          (default false)
%     inspect_window - [t_start t_end] in seconds for the plot
%                                                          (default [0 10])

    if nargin < 1 || isempty(record_id), record_id = '100'; end
    if nargin < 2 || ~isstruct(opts), opts = struct(); end
    opts = apply_defaults(opts);
    record_id = char(string(record_id));

    root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    proc_file = fullfile(root, 'data', 'processed', [record_id '.mat']);
    if ~isfile(proc_file)
        error('Missing %s. Run src/p1_data_filtering/prepare_data.m first.', proc_file);
    end
    S = load(proc_file, 'fs', 'ecg_raw', 'r_peaks');

    detected  = pan_tompkins_detector(S.ecg_raw, S.fs);
    detected  = detected(:);
    reference = double(S.r_peaks(:));
    [TP, FP, FN] = match_rpeaks(detected, reference, round(opts.tolerance_sec * S.fs));

    res = struct('record_id', record_id, 'fs', S.fs, ...
                 'detected', detected, 'reference', reference, ...
                 'TP', TP, 'FP', FP, 'FN', FN, ...
                 'Sensitivity', 100 * TP / max(TP + FN, 1), ...
                 'PPV', 100 * TP / max(TP + FP, 1));

    if opts.verbose
        fprintf('Record %s: ref %d | det %d | TP %d FP %d FN %d | Se %.2f%% | PPV %.2f%%\n', ...
            record_id, numel(reference), numel(detected), TP, FP, FN, ...
            res.Sensitivity, res.PPV);
    end

    if opts.save_csv
        csv_path = fullfile(root, 'results', ['p2_record' record_id '_rpeaks.csv']);
        writetable(table(detected, detected / S.fs, ...
            'VariableNames', {'Sample', 'Time_s'}), csv_path);
        res.csv_path = csv_path;
    end

    if opts.save_figures
        t   = (0:numel(S.ecg_raw) - 1)' / S.fs;
        win = opts.inspect_window;
        in_win = @(p) p(t(p) >= win(1) & t(p) <= win(2));
        d = in_win(detected);
        r = in_win(reference);

        f = figure('Name', ['R-peaks record ' record_id], 'Color', 'w', ...
                   'Position', [100 100 1000 350]);
        if isprop(f, 'Theme'), f.Theme = 'light'; end   % R2025a+: ignore dark desktop theme
        plot(t, S.ecg_raw, 'Color', [0.2 0.2 0.2]); hold on;
        plot(t(r), S.ecg_raw(r), 'gx', 'MarkerSize', 10, 'LineWidth', 1.5);
        plot(t(d), S.ecg_raw(d), 'ro', 'MarkerSize', 7, 'LineWidth', 1.2);
        xlim(win); grid on;
        xlabel('Time (s)'); ylabel('Amplitude (mV)');
        title(sprintf('Record %s - Pan-Tompkins detection (Se %.2f%%, PPV %.2f%%)', ...
            record_id, res.Sensitivity, res.PPV));
        legend('MLII ECG', 'Reference R-peaks', 'Detected R-peaks', 'Location', 'best');

        fig_dir = fullfile(root, 'results', 'figures');
        if ~isfolder(fig_dir), mkdir(fig_dir); end
        exportgraphics(f, fullfile(fig_dir, ['p2_record' record_id '_detection.png']), ...
            'Resolution', 150);
    end
end

function opts = apply_defaults(opts)
    defaults = struct('tolerance_sec', 0.150, 'verbose', true, 'save_csv', false, ...
                      'save_figures', false, 'inspect_window', [0 10]);
    fns = fieldnames(defaults);
    for k = 1:numel(fns)
        f = fns{k};
        if ~isfield(opts, f) || isempty(opts.(f))
            opts.(f) = defaults.(f);
        end
    end
end
