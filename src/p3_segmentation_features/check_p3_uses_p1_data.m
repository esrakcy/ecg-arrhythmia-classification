function ok = check_p3_uses_p1_data(records)
% CHECK_P3_USES_P1_DATA  Verify that Part 3 features come from Part 1 output.
%
%   ok = CHECK_P3_USES_P1_DATA({'100','114'}) checks, for each record, that
%   the r_amp feature of every beat in results/features equals the value of
%   Part 1's filtered MLII signal (ecg_filt, mV) at that beat's R-peak, and
%   that every beat position is one of Part 1's reference r_peaks.
%   Record 114 is the important case: its MLII lead is channel 2.

    if nargin < 1, records = {'100', '114'}; end
    root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    feat_dir = fullfile(root, 'results', 'features');
    S1 = load(fullfile(feat_dir, 'DS1_train_features.mat'), 'DS1_raw');
    S2 = load(fullfile(feat_dir, 'DS2_test_features.mat'), 'DS2_raw');
    T = [S1.DS1_raw; S2.DS2_raw];

    ok = true;
    for k = 1:numel(records)
        rec = char(records{k});
        P = load(fullfile(root, 'data', 'processed', [rec '.mat']), 'ecg_filt', 'r_peaks');
        rows = T(strcmp(T.record_id, rec), :);

        amp_err  = max(abs(rows.r_amp - P.ecg_filt(rows.r_index)));
        on_peaks = all(ismember(rows.r_index, P.r_peaks));
        rec_ok = ~isempty(rows) && amp_err < 1e-12 && on_peaks;
        ok = ok && rec_ok;

        fprintf(['Record %s: %d beats | max |r_amp - ecg_filt(R)| = %.2g mV | ' ...
                 'R-peaks from P1: %d | median r_amp = %.3f mV -> %s\n'], ...
            rec, height(rows), amp_err, on_peaks, median(rows.r_amp), ...
            string(ifelse(rec_ok, 'OK', 'FAIL')));
    end
end

function out = ifelse(c, a, b)
    if c, out = a; else, out = b; end
end
