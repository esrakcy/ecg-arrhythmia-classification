function summary = run_full_project_pipeline(opts)
% RUN_FULL_PROJECT_PIPELINE  Run the whole MIT-BIH AAMI pipeline, Part 1 -> Part 5.
%
%   summary = RUN_FULL_PROJECT_PIPELINE() runs, in order:
%     Part 1  prepare_data.m         data/mitdb -> data/processed (only if
%                                    data/processed is missing or run_p1=true)
%     Part 2  evaluate_p2_44_records Pan-Tompkins Se/PPV on 44 records
%     Part 3  run_full_dataset_pipeline  features -> results/features (only if
%                                    the feature files are missing or run_p3=true)
%     Part 4  classify_beats         weighted LDA -> results/tahmin.mat
%     Part 5  evaluate_beats         DS2 confusion matrix and per-class metrics
%     + step4_visuals_and_importance and summary table figures (results/figures)
%
%   summary = RUN_FULL_PROJECT_PIPELINE(opts) with optional fields:
%     run_p1          force Part 1 (needs the WFDB Toolbox)    (default false)
%     run_p1_checks   run explore_record.m and filter_design.m (default false)
%     run_p2          44-record detector evaluation             (default true)
%     run_p2_single   detect_rpeaks on p2_record_id             (default false)
%     run_p2_demo     run_p2_demo on p2_record_id               (default false)
%     save_p2_figures save the two optional P2 figures          (default false)
%     p2_record_id    record for the optional P2 steps          (default '100')
%     run_p3          force feature extraction                  (default false)
%     classifier      'rusboost' or 'lda' (baseline)            (default 'rusboost')
%     run_analysis    Part 3 analysis figures                   (default true)
%     verbose         print progress                            (default true)

    if nargin < 1 || ~isstruct(opts), opts = struct(); end
    opts = apply_pipeline_defaults(opts);

    % This file lives in <root>/src
    root = fileparts(fileparts(mfilename('fullpath')));
    addpath(genpath(fullfile(root, 'src')));

    p1_dir   = fullfile(root, 'src', 'p1_data_filtering');
    proc_dir = fullfile(root, 'data', 'processed');
    feat_dir = fullfile(root, 'results', 'features');

    ds1_path  = fullfile(feat_dir, 'DS1_train_features.mat');
    ds2_path  = fullfile(feat_dir, 'DS2_test_features.mat');
    pred_path = fullfile(root, 'results', 'tahmin.mat');

    summary = struct('root', root);

    % --- Part 1: data preparation and filtering (44 records -> data/processed) ---
    if opts.run_p1 || ~isfolder(proc_dir)
        p1_script = fullfile(p1_dir, 'prepare_data.m');
        assert(isfile(p1_script), 'Part 1 prepare_data.m not found: %s', p1_script);
        run_script_safe(p1_script);
    end
    summary.p1_done = isfolder(proc_dir);

    % Optional Part 1 single-record exploration / filter design scripts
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

    % --- Part 2: Pan-Tompkins R-peak detection and 44-record evaluation ---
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
            'plot_stages', true);
        summary.p2_demo = run_p2_demo(opts.p2_record_id, p2_demo_opts);
    end

    if opts.run_p2
        p2_opts = struct( ...
            'tolerance_sec', 0.150, ...
            'save_csv', true, ...
            'verbose', opts.verbose);
        summary.p2 = evaluate_p2_44_records(p2_opts);
    end

    % --- Part 3: segmentation, feature extraction and normalisation ---
    % Uses the reference R-peaks so that every beat has a true label;
    % set peak_source = 'detected' to use the Pan-Tompkins peaks instead.
    if opts.run_p3 || ~isfile(ds1_path) || ~isfile(ds2_path)
        p3_opts = struct( ...
            'prefer_processed', true, ...
            'peak_source', 'reference', ...
            'match_tol_sec', 0.150, ...
            'save_files', true, ...
            'verbose', opts.verbose);
        summary.p3 = run_full_dataset_pipeline(p3_opts);
        ds1_path = char(summary.p3.ds1_path);
        ds2_path = char(summary.p3.ds2_path);
    else
        summary.p3_cached = struct('ds1_path', ds1_path, 'ds2_path', ds2_path);
    end

    % --- Part 4: classification trained on DS1 (results/tahmin.mat) ---
    summary.p4 = classify_beats(ds1_path, ds2_path, pred_path, opts.classifier);

    % --- Part 5: DS2 evaluation and confusion matrix ---
    summary.p5 = evaluate_beats(pred_path, ds2_path);

    % --- Optional Part 3 analysis figures ---
    if opts.run_analysis
        summary.analysis = step4_visuals_and_importance(ds1_path, ds2_path);
        summary.analysis_done = true;
    end

    % --- Summary table figures for the presentation ---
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
        'classifier', 'rusboost', ...
        'run_analysis', true, ...
        'verbose', true);
    fns = fieldnames(defaults);
    for i = 1:numel(fns)
        f = fns{i};
        if ~isfield(opts, f) || isempty(opts.(f))
            opts.(f) = defaults.(f);
        end
    end
end

function save_summary_tables_as_figures(summary, root, ds1_path, ds2_path, pred_path)
    fig_dir = fullfile(root, 'results', 'figures');
    if ~isfolder(fig_dir), mkdir(fig_dir); end

    % 1) Part 2 aggregate detector performance (DS1 / DS2 / OVERALL rows;
    %    falls back to the 44-record CSV when Part 2 was not run)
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

    % 2) Pipeline status per part and where its output is stored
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

    % 3) Part 5 per-class AAMI metrics on DS2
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
            sprintf('DS2 AAMI Classification Metrics (%s)', classifier_label(summary)), ...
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
    short_p = strrep(short_p, '\', '/');
end

function lbl = classifier_label(summary)
    lbl = 'RUSBoost';
    if isfield(summary, 'p4') && isfield(summary.p4, 'method') && strcmp(summary.p4.method, 'lda')
        lbl = 'Weighted LDA Baseline';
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
    if isprop(f, 'Theme'), f.Theme = 'light'; end   % R2025a+: ignore dark desktop theme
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
