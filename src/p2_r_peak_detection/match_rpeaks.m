function [TP, FP, FN] = match_rpeaks(detected, reference, tol)
% MATCH_RPEAKS  One-to-one chronological matching of R-peaks.
%   [TP, FP, FN] = MATCH_RPEAKS(detected, reference, tol) compares two
%   lists of sample indices. tol is the matching tolerance in samples
%   (e.g. round(0.150 * fs) for +-150 ms). Same rule as evaluate_detector.m.
%
%   Both sorted lists are walked at the same time:
%     |det - ref| <= tol  -> match (TP), advance both
%     det is too early    -> extra detection (FP), advance det
%     det is too late     -> missed beat (FN), advance ref

    detected  = sort(double(detected(:)));
    reference = sort(double(reference(:)));

    i = 1; j = 1;
    TP = 0; FP = 0; FN = 0;
    while i <= numel(detected) && j <= numel(reference)
        d = detected(i) - reference(j);
        if abs(d) <= tol
            TP = TP + 1; i = i + 1; j = j + 1;
        elseif d < -tol
            FP = FP + 1; i = i + 1;
        else
            FN = FN + 1; j = j + 1;
        end
    end
    % Whatever is left over in either list is unmatched
    FP = FP + numel(detected)  - i + 1;
    FN = FN + numel(reference) - j + 1;
end
