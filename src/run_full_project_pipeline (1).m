function summary = run_full_project_pipeline(opts)
% RUN_FULL_PROJECT_PIPELINE Unified P1 -> P5 runner for MIT-BIH AAMI pipeline.

    if nargin < 1 || ~isstruct(opts), opts = struct(); end
    opts = apply_pipeline_defaults(opts);

    root = resolve_repo_root(pwd);
    addpath(genpath(fullfile(root, 'src')));

    p1_dir   = fullfile(root, 'src', 'p1_data_filtering');
    p2_dir   = fullfile(root, 'src', 'p2_rpeak_detection'); %#ok<NASGU>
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

    % --- Opsiyonel P3 analiz figurleri ---
    if opts.run_analysis
        cands = { ...
            fullfile(root, 'src', 'p3_segmentation_features', 'step4_analysis.m'), ...
            fullfile(root, 'src', 'p3_segmentation_features', 'step4_anaylsis.m')};
        for k = 1:numel(cands)
            if isfile(cands{k})
                run_script_safe(cands{k});
                summary.analysis_done = true;
                break;
            end
        end
    end

    % --- Sunum icin ozet tablo figurleri ---
    save_summary_tables_as_figures(summary, root, ds1_path, ds2_path, pred_path);
end

function run_script_safe(script_path)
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

function save_summary_tables_as_figures(summary, root, ds1_path, ds2_path, pred_path)
    fig_dir = fullfile(root, 'results', 'figures');
    if ~isfolder(fig_dir), mkdir(fig_dir); end

    % 1) P2 Genel Performans Tablosu (DS1 / DS2 / OVERALL — 44 satirlik tabloyu atlar)
    agg = pick_aggregate_table(summary);
    if ~isempty(agg) && all(ismember({'TP', 'FP', 'FN', 'Sensitivity', 'PPV'}, agg.Properties.VariableNames))
        if ismember('Group', agg.Properties.VariableNames)
            rows1 = cellstr(string(agg.Group));
        elseif ~isempty(agg.Properties.RowNames)
            rows1 = cellstr(agg.Properties.RowNames);
        else
            rows1 = arrayfun(@(k) sprintf('Row %d', k), (1:height(agg))', 'UniformOutput', false);
        end
        data1 = [ ...
            cellstr(string(agg.TP)), cellstr(string(agg.FP)), cellstr(string(agg.FN)), ...
            cellstr(compose('%.3f%%', double(agg.Sensitivity))), ...
            cellstr(compose('%.3f%%', double(agg.PPV)))];
        draw_styled_table(data1, {'TP', 'FP', 'FN', 'Sensitivity', 'PPV'}, rows1, ...
            'Pan-Tompkins 44-Record Aggregate Performance', ...
            fullfile(fig_dir, 'table_p2_aggregate.png'), [100 100 880 270]);
    else
        csv_fp = fullfile(root, 'results', 'pan_tompkins_results_44_records.csv');
        if isfile(csv_fp)
            T = readtable(csv_fp);
            if all(ismember({'Dataset', 'TP', 'FP', 'FN'}, T.Properties.VariableNames))
                groups = {'DS1'; 'DS2'; 'OVERALL'};
                rows_c = cell(3, 5);
                for g = 1:3
                    if g <= 2
                        mask = strcmp(string(T.Dataset), groups{g});
                    else
                        mask = true(height(T), 1);
                    end
                    tp = sum(T.TP(mask));
                    fp = sum(T.FP(mask));
                    fn = sum(T.FN(mask));
                    se = 100 * tp / max(tp + fn, 1);
                    ppv = 100 * tp / max(tp + fp, 1);
                    rows_c(g, :) = {num2str(tp), num2str(fp), num2str(fn), sprintf('%.3f%%', se), sprintf('%.3f%%', ppv)};
                end
                draw_styled_table(rows_c, {'TP', 'FP', 'FN', 'Sensitivity', 'PPV'}, groups, ...
                    'Pan-Tompkins 44-Record Aggregate Performance', ...
                    fullfile(fig_dir, 'table_p2_aggregate.png'), [100 100 880 270]);
            end
        end
    end

    % 2) P3 / Boru Hatti Ozeti Tablosu (tasmasiz satirlar)
    p3_mode = 'Computed';
    if isfield(summary, 'p3_cached')
        p3_mode = 'Cached';
    end
    ds1_short = shorten_artifact_path(ds1_path, root);
    ds2_short = shorten_artifact_path(ds2_path, root);
    pred_short = shorten_artifact_path(pred_path, root);

    p3_rows = { ...
        'P1', ternary(isfield(summary, 'p1_done') && summary.p1_done, 'OK', 'Check'), 'data/processed'; ...
        'P2', ternary(isfield(summary, 'p2'), 'OK', 'Skipped'), 'results/pan_tompkins_results_44_records.csv'; ...
        'P3', p3_mode, [ds1_short newline ds2_short]; ...
        'P4', ternary(isfield(summary, 'p4'), 'OK', 'Check'), pred_short; ...
        'P5', ternary(isfield(summary, 'p5'), 'OK', 'Check'), 'results/figures/'};
    draw_styled_table(p3_rows(:, 2:3), {'Status', 'Artifact / Cache'}, p3_rows(:, 1), ...
        'P1-P5 Pipeline & P3 Feature Cache Summary', ...
        fullfile(fig_dir, 'table_p3_pipeline_summary.png'), [100 100 1140 390]);

    % 3) P5 AAMI Sinif Metrikleri Tablosu
    m = [];
    if isfield(summary, 'p5')
        m = pick_first_table(summary.p5, {'metrics', 'metrics_table', 'class_metrics', 'table', 'summary'});
    end
    if ~isempty(m) && all(ismember({'TrueCount', 'PredCount', 'Precision', 'Recall', 'F1'}, m.Properties.VariableNames))
        if ismember('Class', m.Properties.VariableNames)
            rows2 = cellstr(string(m.Class));
        elseif ~isempty(m.Properties.RowNames)
            rows2 = cellstr(m.Properties.RowNames);
        else
            rows2 = {'N (1)', 'S (2)', 'V (3)', 'F (4)', 'Q (5)'};
        end
        data2 = [ ...
            cellstr(string(m.TrueCount)), cellstr(string(m.PredCount)), ...
            cellstr(compose('%.3f', double(m.Precision))), ...
            cellstr(compose('%.3f', double(m.Recall))), ...
            cellstr(compose('%.3f', double(m.F1)))];
        draw_styled_table(data2, {'True', 'Pred', 'Precision', 'Recall', 'F1'}, rows2, ...
            'DS2 AAMI Classification Metrics (LDA Baseline)', ...
            fullfile(fig_dir, 'table_p5_metrics.png'), [100 100 880 340]);
    end
end

function agg = pick_aggregate_table(summary)
    agg = [];
    if ~isfield(summary, 'p2') || ~isstruct(summary.p2), return; end
    s = summary.p2;
    candidates = {'aggregate', 'aggTable', 'summary_table', 'overall_table'};
    for i = 1:numel(candidates)
        f = candidates{i};
        if isfield(s, f) && istable(s.(f)) && height(s.(f)) <= 10
            agg = s.(f);
            return;
        end
    end
    fns = fieldnames(s);
    for i = 1:numel(fns)
        t = s.(fns{i});
        if istable(t) && height(t) <= 10 && all(ismember({'TP', 'FP', 'FN'}, t.Properties.VariableNames))
            agg = t;
            return;
        end
    end
end

function short_p = shorten_artifact_path(fp, root)
    s = char(fp);
    prefix = [char(root) filesep];
    if startsWith(s, prefix)
        short_p = s(numel(prefix)+1:end);
    else
        short_p = s;
    end
end

function out = ternary(cond, a, b)
    if cond, out = a; else, out = b; end
end

function tbl = pick_first_table(s, candidates)
    tbl = [];
    if istable(s)
        tbl = s;
        return;
    end
    if ~isstruct(s), return; end
    for i = 1:numel(candidates)
        f = candidates{i};
        if isfield(s, f) && istable(s.(f))
            tbl = s.(f);
            return;
        end
    end
    fns = fieldnames(s);
    for i = 1:numel(fns)
        if istable(s.(fns{i}))
            tbl = s.(fns{i});
            return;
        end
    end
end

function draw_styled_table(data, col_names, row_names, title_str, out_path, pos)
    nR = numel(row_names);
    nC = numel(col_names);

    f = figure('Name', title_str, 'NumberTitle', 'off', 'Color', 'w', 'Position', pos);
    ax = axes(f, 'Position', [0.02 0.04 0.96 0.80]);
    axis(ax, [0 nC+1 0 nR+1]);
    axis(ax, 'off');
    set(ax, 'YDir', 'reverse');

    annotation(f, 'textbox', [0.02 0.86 0.96 0.12], ...
        'String', title_str, 'EdgeColor', 'none', ...
        'FontSize', 13, 'FontWeight', 'bold', 'Color', [0.1 0.15 0.25], ...
        'Interpreter', 'none');

    for c = 0:nC
        rectangle(ax, 'Position', [c 0 1 1], 'FaceColor', [0.15 0.35 0.60], 'EdgeColor', 'w');
        lbl = 'Stage / Group';
        if c > 0, lbl = col_names{c}; end
        text(ax, c+0.5, 0.5, lbl, 'Color', 'w', 'FontWeight', 'bold', ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
            'FontSize', 10, 'Interpreter', 'none');
    end

    for r = 1:nR
        bg = [0.95 0.97 0.99];
        if mod(r, 2) == 0, bg = [1 1 1]; end
        rectangle(ax, 'Position', [0 r 1 1], 'FaceColor', [0.88 0.92 0.96], 'EdgeColor', [0.75 0.8 0.85]);
        text(ax, 0.5, r+0.5, row_names{r}, 'FontWeight', 'bold', ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
            'FontSize', 9.5, 'Interpreter', 'none');
        for c = 1:nC
            rectangle(ax, 'Position', [c r 1 1], 'FaceColor', bg, 'EdgeColor', [0.75 0.8 0.85]);
            text(ax, c+0.5, r+0.5, data{r, c}, ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                'FontSize', 8.8, 'Interpreter', 'none', 'Clipping', 'on');
        end
    end

    exportgraphics(f, out_path, 'Resolution', 200);
end
