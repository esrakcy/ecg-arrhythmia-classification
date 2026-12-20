function summary = run_full_project_pipeline(opts)
% RUN_FULL_PROJECT_PIPELINE Unified P1 -> P5 runner for MIT-BIH AAMI pipeline.

    if nargin < 1 || ~isstruct(opts), opts = struct(); end
    opts = apply_pipeline_defaults(opts);

    root = resolve_repo_root(pwd);
    addpath(genpath(fullfile(root, 'src')));

    p1_dir   = fullfile(root, 'src', 'p1_data_filtering');
    p2_dir   = fullfile(root, 'src', 'p2_rpeak_detection');
    proc_dir = fullfile(root, 'data', 'processed');
    feat_dir = fullfile(root, 'results', 'features');

    ds1_path  = fullfile(feat_dir, 'DS1_train_features.mat');
    ds2_path  = fullfile(feat_dir, 'DS2_test_features.mat');
    pred_path = fullfile(root, 'results', 'tahmin.mat');

    summary = struct('root', root);

    % --- P1: Veri hazirlama ve filtreleme (44 kayit -> data/processed) ---
    if opts.run_p1
        p1_script = fullfile(p1_dir, 'prepare_data.m');
        assert(isfile(p1_script), 'P1 prepare_data.m bulunamadi: %s', p1_script);
        run_script_safe(p1_script);
        summary.p1_done = true;
    else
        summary.p1_done = isfolder(proc_dir);
    end

    % Opsiyonel P1 tek kayit inceleme / filtre spektrum betikleri
    if opts.run_p1_checks
        p1_checks = struct();
        explore_fp = fullfile(p1_dir, 'explore_record.m');
        design_fp  = fullfile(p1_dir, 'filter_design.m');
        if isfile(explore_fp)
            run_script_safe(explore_fp);
            p1_checks.explore_done = true;
        end
        if isfile(design_fp)
            run_script_safe(design_fp);
            p1_checks.filter_design_done = true;
        end
        summary.p1_checks = p1_checks;
    end

    % --- P2: Pan-Tompkins R-tepe tespiti ve 44 kayit degerlendirmesi ---
    if opts.run_p2_single
        p2_single_opts = struct( ...
            'verbose', opts.verbose, ...
            'save_csv', true, ...
            'save_figures', opts.save_p2_figures, ...
            'inspect_window', [100 110]);
        summary.p2_single = detect_rpeaks(opts.p2_record_id, p2_single_opts);
    end

    if opts.run_p2_demo
        p2_demo_opts = struct( ...
            'save_figures', opts.save_p2_figures, ...
            'plot_stages', true, ...
            'pt_opts', opts.pt_opts);
        summary.p2_demo = run_p2_demo(opts.p2_record_id, p2_demo_opts);
    end

    if opts.run_p2
        p2_opts = struct( ...
            'prefer_processed', true, ...
            'tolerance_sec', 0.150, ...
            'save_csv', true, ...
            'verbose', opts.verbose, ...
            'pt_opts', opts.pt_opts);
        summary.p2 = evaluate_p2_44_records(p2_opts);
    end

    % --- P3: Segmentasyon, ozellik cikarma ve normalizasyon ---
    if opts.run_p3 || ~isfile(ds1_path) || ~isfile(ds2_path)
        p3_opts = struct( ...
            'prefer_processed', true, ...
            'peak_source', 'reference', ...
            'match_tol_sec', 0.150, ...
            'save_files', true, ...
            'save_version', 'v7', ...
            'local_staging', true, ...
            'checkpoint_every', 5, ...
            'resume', opts.resume_p3, ...
            'overwrite', opts.overwrite_p3, ...
            'verbose', opts.verbose, ...
            'pt_opts', opts.pt_opts);
        summary.p3 = run_full_dataset_pipeline(p3_opts);
        ds1_path = char(summary.p3.ds1_path);
        ds2_path = char(summary.p3.ds2_path);
    else
        summary.p3_cached = struct('ds1_path', ds1_path, 'ds2_path', ds2_path);
    end

    % --- P4: Agirlikli LDA siniflandirma (results/tahmin.mat) ---
    summary.p4 = classify_beats(ds1_path, ds2_path, pred_path);

    % --- P5: DS2 degerlendirme ve karisiklik matrisi ---
    summary.p5 = evaluate_beats(pred_path, ds2_path);

    % --- P3 analiz figurleri ---
    if opts.run_analysis
        step4_script = fullfile(root, 'src', 'p3_segmentation_features', 'step4_anaylsis.m');
        if isfile(step4_script)
            run_script_safe(step4_script);
            summary.analysis_done = true;
        end
    end
end

function run_script_safe(script_path)
    % Script icindeki clear/close all cagrisinin pipeline degiskenlerini silmesini onler.
    orig_pwd = pwd;
    cleanup_pwd = onCleanup(@() cd(orig_pwd)); %#ok<NASGU>
    run(script_path);
end

function opts = apply_pipeline_defaults(opts)
    defaults = struct( ...
        'run_p1', false, ...
        'run_p1_checks', false, ...
        'run_p2', true, ...
        'run_p2_single', false, ...
        'run_p2_demo', false, ...
        'save_p2_figures', false, ...
        'p2_record_id', '100', ...
        'run_p3', false, ...
        'resume_p3', true, ...
        'overwrite_p3', false, ...
        'run_analysis', true, ...
        'verbose', true, ...
        'pt_opts', struct( ...
            'refractory_sec', 0.30, ...
            'search_window_sec', 0.10, ...
            'min_distance_sec', 0.12, ...
            'use_abs_peak', true));
    fns = fieldnames(defaults);
    for i = 1:numel(fns)
        f = fns{i};
        if ~isfield(opts, f) || isempty(opts.(f))
            opts.(f) = defaults.(f);
        end
    end
end

function root = resolve_repo_root(start_dir)
    here = fileparts(mfilename('fullpath'));
    candidates = {start_dir, fileparts(here), fileparts(fileparts(here)), '/MATLAB Drive'};
    for i = 1:numel(candidates)
        c = candidates{i};
        if isfolder(fullfile(c, 'data', 'mitdb')) || ...
           isfolder(fullfile(c, 'data', 'processed')) || ...
           isfolder(fullfile(c, 'results', 'features'))
            root = c;
            return;
        end
    end
    root = start_dir;
end
