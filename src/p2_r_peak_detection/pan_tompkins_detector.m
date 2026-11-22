
function [detected_peaks, info] = pan_tompkins_detector(ecg, Fs)
% PAN_TOMPKINS_DETECTOR
% Pan-Tompkins based R-peak detection with adaptive thresholding
% and enhanced search-back.
%
% Inputs:
%   ecg : Single-lead ECG signal
%   Fs  : Sampling frequency
%
% Outputs:
%   detected_peaks : Detected R-peak sample indices
%   info           : Intermediate processing information

%% 1. Prepare signal

ecg = ecg(:);

if isempty(ecg) || Fs <= 0
    error('ECG signal and sampling frequency must be valid.');
end

if any(~isfinite(ecg))
    error('ECG signal contains NaN or Inf values.');
end

N = length(ecg);

if N < 3*Fs
    error('ECG signal must contain at least 3 seconds of data.');
end

%% 2. Band-pass filtering (5-15 Hz)

[b,a] = butter(2, [5 15]/(Fs/2), 'bandpass');
filtered_ecg = filtfilt(b,a,ecg);

%% 3. Five-point derivative

derivative_ecg = zeros(size(filtered_ecg));

for n = 3:N-2
    derivative_ecg(n) = ( ...
        2*filtered_ecg(n+2) ...
        + filtered_ecg(n+1) ...
        - filtered_ecg(n-1) ...
        - 2*filtered_ecg(n-2))/8;
end

%% 4. Squaring

squared_ecg = derivative_ecg.^2;

%% 5. Moving window integration (150 ms)

window_size = round(0.150*Fs);
integrated_ecg = movmean(squared_ecg,window_size);

%% 6. Candidate peak detection

min_distance = round(0.12*Fs);

[candidate_values,candidate_locs] = findpeaks( ...
    integrated_ecg, ...
    'MinPeakDistance',min_distance);

if isempty(candidate_locs)
    detected_peaks = [];
    info = struct();
    return;
end

%% 7. Initialize adaptive thresholds

initial_idx = candidate_locs <= 2*Fs;
initial_values = candidate_values(initial_idx);

if length(initial_values) < 3
    initial_values = candidate_values(1:min(10,length(candidate_values)));
end

sorted_initial = sort(initial_values);

n_initial = length(sorted_initial);

lower_count = max(1,ceil(n_initial/2));
upper_start = max(1,ceil(n_initial/2));

NPKI = median(sorted_initial(1:lower_count));
SPKI = median(sorted_initial(upper_start:end));

if SPKI <= NPKI
    SPKI = max(sorted_initial);
end

threshold1 = NPKI + 0.25*(SPKI-NPKI);
threshold2 = 0.5*threshold1;

%% 8. Adaptive thresholding and online search-back

refractory_samples = round(0.3*Fs);

accepted_locs = [];
accepted_values = [];

rejected_locs = [];
rejected_values = [];
rejected_thresholds = [];
recovered_flags = [];

threshold_history = zeros(size(candidate_locs));
threshold2_history = zeros(size(candidate_locs));
spki_history = zeros(size(candidate_locs));
npki_history = zeros(size(candidate_locs));

for i = 1:length(candidate_locs)

    current_loc = candidate_locs(i);
    current_value = candidate_values(i);

    %% 8.1 Search-back if a long RR gap occurs

    while ~isempty(accepted_locs)

        if length(accepted_locs) >= 2
            rr_intervals = diff(accepted_locs);
            recent_rr = rr_intervals( ...
                max(1,end-7):end);
            rr_avg = median(recent_rr);
        else
            rr_avg = 0.8*Fs;
        end

        missed_limit = 1.66*rr_avg;

        if current_loc-accepted_locs(end) <= missed_limit
            break;
        end

        % Search rejected candidates in the missed interval
        in_gap = rejected_locs > ...
            accepted_locs(end)+refractory_samples & ...
            rejected_locs < current_loc-refractory_samples;

        available = ~recovered_flags;

        % Use the second threshold, with a fallback level
        eligible = in_gap & available & ...
            (rejected_values >= 0.5*rejected_thresholds);

        if ~any(eligible)
            break;
        end

        eligible_indices = find(eligible);

        [~,strongest_index] = max( ...
            rejected_values(eligible_indices));

        selected_index = eligible_indices(strongest_index);

        recovered_loc = rejected_locs(selected_index);
        recovered_value = rejected_values(selected_index);

        accepted_locs(end+1) = recovered_loc;
        accepted_values(end+1) = recovered_value;

        recovered_flags(selected_index) = true;

        % Update signal peak estimate
        SPKI = 0.125*recovered_value + 0.875*SPKI;

        threshold1 = NPKI + 0.25*(SPKI-NPKI);
        threshold2 = 0.5*threshold1;

    end

    %% 8.2 Evaluate current candidate

    threshold_history(i) = threshold1;
    threshold2_history(i) = threshold2;
    spki_history(i) = SPKI;
    npki_history(i) = NPKI;

    if current_value >= threshold1

        if isempty(accepted_locs) || ...
                current_loc-accepted_locs(end) >= refractory_samples

            accepted_locs(end+1) = current_loc;
            accepted_values(end+1) = current_value;

            SPKI = 0.125*current_value + 0.875*SPKI;

        elseif current_value > accepted_values(end)

            accepted_locs(end) = current_loc;
            accepted_values(end) = current_value;

            SPKI = 0.125*current_value + 0.875*SPKI;

        else

            NPKI = 0.125*current_value + 0.875*NPKI;

            rejected_locs(end+1) = current_loc;
            rejected_values(end+1) = current_value;
            rejected_thresholds(end+1) = threshold2;
            recovered_flags(end+1) = false;

        end

    else

        NPKI = 0.125*current_value + 0.875*NPKI;

        rejected_locs(end+1) = current_loc;
        rejected_values(end+1) = current_value;
        rejected_thresholds(end+1) = threshold2;
        recovered_flags(end+1) = false;

    end

    threshold1 = NPKI + 0.25*(SPKI-NPKI);
    threshold2 = 0.5*threshold1;

end

%% 9. Final search-back for remaining gaps

if length(accepted_locs) >= 2

    [accepted_locs,order] = sort(accepted_locs);
    accepted_values = accepted_values(order);

    for k = 1:length(accepted_locs)-1

        rr_intervals = diff(accepted_locs);
        rr_avg = median(rr_intervals( ...
            max(1,length(rr_intervals)-7):end));

        gap = accepted_locs(k+1)-accepted_locs(k);

        if gap > 1.66*rr_avg

            in_gap = rejected_locs > ...
                accepted_locs(k)+refractory_samples & ...
                rejected_locs < ...
                accepted_locs(k+1)-refractory_samples;

            eligible = in_gap & ~recovered_flags & ...
                (rejected_values >= 0.5*rejected_thresholds);

            if any(eligible)

                eligible_indices = find(eligible);

                [~,strongest_index] = max( ...
                    rejected_values(eligible_indices));

                selected_index = eligible_indices(strongest_index);

                accepted_locs(end+1) = rejected_locs(selected_index);
                accepted_values(end+1) = rejected_values(selected_index);

                recovered_flags(selected_index) = true;

            end
        end
    end
end

%% 10. R-peak localization

localized_peaks = [];

search_window = round(0.1*Fs);

for i = 1:length(accepted_locs)

    center = accepted_locs(i);

    left = max(1,center-search_window);
    right = min(N,center+search_window);

    [~,local_max] = max(abs(filtered_ecg(left:right)));

    r_location = left+local_max-1;

    localized_peaks(end+1) = r_location;

end

%% 11. Final refractory check

localized_peaks = unique(localized_peaks,'sorted');

detected_peaks = [];

for i = 1:length(localized_peaks)

    current_peak = localized_peaks(i);

    if isempty(detected_peaks) || ...
            current_peak-detected_peaks(end) >= refractory_samples

        detected_peaks(end+1) = current_peak;

    elseif abs(filtered_ecg(current_peak)) > ...
            abs(filtered_ecg(detected_peaks(end)))

        detected_peaks(end) = current_peak;

    end

end

%% 12. Return intermediate information

info = struct();

info.filtered_ecg = filtered_ecg;
info.derivative_ecg = derivative_ecg;
info.squared_ecg = squared_ecg;
info.integrated_ecg = integrated_ecg;

info.candidate_locs = candidate_locs;
info.candidate_values = candidate_values;

info.accepted_locs = accepted_locs;
info.accepted_values = accepted_values;

info.rejected_locs = rejected_locs;
info.rejected_values = rejected_values;

info.threshold_history = threshold_history;
info.threshold2_history = threshold2_history;
info.spki_history = spki_history;
info.npki_history = npki_history;

info.recovered_flags = recovered_flags;
info.Fs = Fs;

end
