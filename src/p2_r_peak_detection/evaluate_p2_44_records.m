function out = evaluate_p2_44_records(opts)
% EVALUATE_P2_44_RECORDS  Evaluate the Pan-Tompkins detector on all 44 records.
%
%   out = EVALUATE_P2_44_RECORDS() runs pan_tompkins_detector on every
%   DS1/DS2 record and compares the detected R-peaks with the reference
%   beat annotations using a +-150 ms one-to-one matching window.
%
%   out = EVALUATE_P2_44_RECORDS(opts) with optional fields:
%     tolerance_sec - matching tolerance in seconds   (default 0.150)
%     save_csv      - write the per-record CSV        (default true)
%     verbose       - print progress and totals       (default true)
%   Other fields (e.g. pt_opts) are ignored: pan_tompkins_detector uses
%   fixed parameters (300 ms refractory, 120 ms min distance, 100 ms
%   search window).
%
%   Input data:
%     data/processed/<rec>.mat, written by Part 1 (prepare_data.m).
%     ecg_raw is the MLII lead in mV (channel 2 in record 114) and
%     r_peaks are the reference beat positions (1-based samples).
%
%   Output struct:
%     out.per_record - 44-row table: Record, Dataset, Reference, Detected,
%                      TP, FP, FN, Sensitivity, PPV  (Se and PPV in %)
%     out.aggregate  - 3-row table: Group (DS1/DS2/OVERALL), TP, FP, FN,
%                      Sensitivity, PPV
%     out.csv_path   - path of the saved CSV ('' if save_csv is false)
%
%   The detection and matching logic is taken from evaluate_detector.m.
%   Only the data source changed: the original script read channel 1
%   with rdsamp, which is not MLII for record 114.

    if nargin < 1 || ~isstruct(opts), opts = struct(); end
    opts = apply_defaults(opts);

    % Project root = two levels above src/p2_r_peak_detection
    root     = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    proc_dir = fullfile(root, 'data', 'processed');
    if ~isfolder(proc_dir)
        error(['data/processed not found (%s).\n' ...
               'Run src/p1_data_filtering/prepare_data.m first.'], proc_dir);
    end

    % Inter-patient split (de Chazal et al., 2004)
    DS1 = {'101','106','108','109','112','114','115','116', ...
           '118','119','122','124','201','203','205','207', ...
           '208','209','215','220','223','230'};
    DS2 = {'100','103','105','111','113','117','121','123', ...
           '200','202','210','212','213','214','219','221', ...
           '222','228','231','232','233','234'};
    records = [DS1 DS2];
    n_rec   = numel(records);

    % Pre-allocate one value per record
    dataset   = strings(n_rec, 1);
    n_ref     = zeros(n_rec, 1);
    n_det     = zeros(n_rec, 1);
    TP        = zeros(n_rec, 1);
    FP        = zeros(n_rec, 1);
    FN        = zeros(n_rec, 1);

    for r = 1:n_rec
        rec = records{r};
        proc_file = fullfile(proc_dir, [rec '.mat']);
        if ~isfile(proc_file)
            error('Missing processed file: %s', proc_file);
        end
        S = load(proc_file, 'fs', 'ecg_raw', 'r_peaks');

        if ismember(rec, DS1), dataset(r) = "DS1"; else, dataset(r) = "DS2"; end

        % Detector runs on the raw MLII signal, as in the original P2 script
        % (it applies its own 5-15 Hz band-pass internally).
        detected  = pan_tompkins_detector(S.ecg_raw, S.fs);
        reference = S.r_peaks;

        tol = round(opts.tolerance_sec * S.fs);
        [TP(r), FP(r), FN(r)] = match_rpeaks(detected, reference, tol);
        n_ref(r) = numel(reference);
        n_det(r) = numel(detected);

        if opts.verbose
            fprintf('%s (%s): ref %5d | det %5d | TP %5d FP %4d FN %4d\n', ...
                rec, dataset(r), n_ref(r), n_det(r), TP(r), FP(r), FN(r));
        end
    end

    % Per-record table (Se = TP/(TP+FN), PPV = TP/(TP+FP), in percent)
    Se  = 100 * TP ./ max(TP + FN, 1);
    PPV = 100 * TP ./ max(TP + FP, 1);
    per_record = table(string(records(:)), dataset, n_ref, n_det, TP, FP, FN, Se, PPV, ...
        'VariableNames', {'Record','Dataset','Reference','Detected', ...
                          'TP','FP','FN','Sensitivity','PPV'});

    % Aggregate table: sum the counts first, then compute Se and PPV
    groups = ["DS1"; "DS2"; "OVERALL"];
    masks  = {dataset == "DS1", dataset == "DS2", true(n_rec, 1)};
    g_TP = zeros(3, 1); g_FP = zeros(3, 1); g_FN = zeros(3, 1);
    for g = 1:3
        g_TP(g) = sum(TP(masks{g}));
        g_FP(g) = sum(FP(masks{g}));
        g_FN(g) = sum(FN(masks{g}));
    end
    aggregate = table(groups, g_TP, g_FP, g_FN, ...
        100 * g_TP ./ max(g_TP + g_FN, 1), 100 * g_TP ./ max(g_TP + g_FP, 1), ...
        'VariableNames', {'Group','TP','FP','FN','Sensitivity','PPV'});

    csv_path = '';
    if opts.save_csv
        res_dir = fullfile(root, 'results');
        if ~isfolder(res_dir), mkdir(res_dir); end
        csv_path = fullfile(res_dir, 'pan_tompkins_results_44_records.csv');
        writetable(per_record, csv_path);
    end

    if opts.verbose
        fprintf('\nPan-Tompkins aggregate performance (tolerance %.0f ms):\n', ...
            1000 * opts.tolerance_sec);
        disp(aggregate);
        if ~isempty(csv_path), fprintf('Saved: %s\n', csv_path); end
    end

    out = struct('per_record', per_record, 'aggregate', aggregate, ...
                 'csv_path', csv_path);
end

function opts = apply_defaults(opts)
    defaults = struct('tolerance_sec', 0.150, 'save_csv', true, 'verbose', true);
    fns = fieldnames(defaults);
    for k = 1:numel(fns)
        f = fns{k};
        if ~isfield(opts, f) || isempty(opts.(f))
            opts.(f) = defaults.(f);
        end
    end
end
