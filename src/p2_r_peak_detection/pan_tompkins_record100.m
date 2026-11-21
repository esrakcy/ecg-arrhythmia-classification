clc;
clear;
close all;

%% 1. DATA LOADING

dataFolder = '/MATLAB Drive/WFDB_Project/MIT_BIH_Data';
recordID = '100';

oldFolder = pwd;
cd(dataFolder);

[ecg, Fs, tm] = rdsamp(recordID, 1);
[ann, anntype] = rdann(recordID, 'atr');

cd(oldFolder);

ecg = ecg(:);
tm = tm(:);
ann = ann(:);

N = length(ecg);

fprintf('\nRecord: %s\n', recordID);
fprintf('Sampling frequency: %d Hz\n', Fs);
fprintf('Signal length: %d samples\n', N);
fprintf('Signal duration: %.2f seconds\n', N/Fs);


%% 2. BAND-PASS FILTER (5-15 Hz)

[b,a] = butter(2, [5 15]/(Fs/2), 'bandpass');

filtered_ecg = filtfilt(b,a,ecg);


%% 3. FIVE-POINT DERIVATIVE

derivative_ecg = zeros(size(filtered_ecg));

for n = 3:N-2

    derivative_ecg(n) = ( ...
        2*filtered_ecg(n+2) ...
        + filtered_ecg(n+1) ...
        - filtered_ecg(n-1) ...
        - 2*filtered_ecg(n-2))/8;

end


%% 4. SQUARING

squared_ecg = derivative_ecg.^2;


%% 5. MOVING WINDOW INTEGRATION (150 ms)

window_size = round(0.150*Fs);

integrated_ecg = movmean(squared_ecg,window_size);


%% 6. CANDIDATE PEAK DETECTION

min_distance = round(0.12*Fs);

[candidate_values,candidate_locs] = findpeaks( ...
    integrated_ecg, ...
    'MinPeakDistance',min_distance);

fprintf('\nCandidate peaks: %d\n',length(candidate_locs));


%% 7. ADAPTIVE THRESHOLDING (SPKI / NPKI)

refractory_samples = round(0.2*Fs);

% Initial values from first 2 seconds
initial_idx = candidate_locs <= 2*Fs;

initial_values = candidate_values(initial_idx);

if isempty(initial_values)
    error('No candidate peaks in initial 2 seconds.');
end

initial_max = max(initial_values);

noise_initial = initial_values(initial_values < 0.5*initial_max);

SPKI = initial_max;

if isempty(noise_initial)
    NPKI = 0.1*SPKI;
else
    NPKI = mean(noise_initial);
end

threshold1 = NPKI + 0.25*(SPKI-NPKI);
threshold2 = 0.5*threshold1;

accepted_locs = [];
accepted_values = [];

rejected_locs = [];
rejected_values = [];
rejected_thresholds = [];

for i = 1:length(candidate_locs)

    current_loc = candidate_locs(i);
    current_value = candidate_values(i);

    if current_value >= threshold1

        if isempty(accepted_locs) || ...
                current_loc-accepted_locs(end) >= refractory_samples

            accepted_locs(end+1) = current_loc;
            accepted_values(end+1) = current_value;

            SPKI = 0.125*current_value + 0.875*SPKI;

        elseif current_value > accepted_values(end)

            % Replace weaker peak inside refractory period
            accepted_locs(end) = current_loc;
            accepted_values(end) = current_value;

            SPKI = 0.125*current_value + 0.875*SPKI;

        else

            NPKI = 0.125*current_value + 0.875*NPKI;

        end

    else

        rejected_locs(end+1) = current_loc;
        rejected_values(end+1) = current_value;
        rejected_thresholds(end+1) = threshold2;

        NPKI = 0.125*current_value + 0.875*NPKI;

    end

    threshold1 = NPKI + 0.25*(SPKI-NPKI);
    threshold2 = 0.5*threshold1;

end

fprintf('Accepted before search-back: %d\n', ...
    length(accepted_locs));

fprintf('Rejected candidates: %d\n', ...
    length(rejected_locs));


%% 8. SEARCH-BACK

if length(accepted_locs) >= 2

    rr_intervals = diff(accepted_locs);

    rr_avg = mean(rr_intervals(max(1,length(rr_intervals)-7):end));

    for k = 1:length(accepted_locs)-1

        gap = accepted_locs(k+1)-accepted_locs(k);

        if gap > 1.66*rr_avg

            in_gap = rejected_locs > ...
                accepted_locs(k)+refractory_samples & ...
                rejected_locs < ...
                accepted_locs(k+1)-refractory_samples;

            eligible = in_gap & ...
                rejected_values >= rejected_thresholds;

            if any(eligible)

                candidate_indices = find(eligible);

                [~,strongest_index] = max( ...
                    rejected_values(candidate_indices));

                selected_index = candidate_indices(strongest_index);

                accepted_locs(end+1) = rejected_locs(selected_index);
                accepted_values(end+1) = rejected_values(selected_index);

                [accepted_locs,order] = sort(accepted_locs);
                accepted_values = accepted_values(order);

            end
        end
    end
end

fprintf('Accepted after search-back: %d\n', ...
    length(accepted_locs));


%% 9. R-PEAK LOCALIZATION

detected_peaks = [];

search_window = round(0.1*Fs);

for i = 1:length(accepted_locs)

    center = accepted_locs(i);

    left = max(1,center-search_window);
    right = min(N,center+search_window);

    [~,local_max] = max(filtered_ecg(left:right));

    r_location = left+local_max-1;

    detected_peaks(end+1) = r_location;

end

% Sort and remove duplicate locations
detected_peaks = unique(detected_peaks,'sorted');

% Apply refractory period again after localization
final_peaks = [];

for i = 1:length(detected_peaks)

    current_peak = detected_peaks(i);

    if isempty(final_peaks) || ...
            current_peak-final_peaks(end) >= refractory_samples

        final_peaks(end+1) = current_peak;

    elseif filtered_ecg(current_peak) > ...
            filtered_ecg(final_peaks(end))

        final_peaks(end) = current_peak;

    end
end

detected_peaks = final_peaks;

fprintf('Final detected R peaks: %d\n', ...
    length(detected_peaks));


%% 10. LOAD REFERENCE ANNOTATIONS

if ischar(anntype)
    ann_symbols = cellstr(anntype);
else
    ann_symbols = cellstr(string(anntype));
end

ann_symbols = strtrim(ann_symbols);

valid_symbols = {'N','L','R','A','a','J','S', ...
    'V','E','F','e','j','/','f','Q'};

valid_idx = ismember(ann_symbols,valid_symbols);

% WFDB annotation positions are converted to MATLAB indexing
reference_peaks = ann(valid_idx)+1;

reference_peaks = reference_peaks( ...
    reference_peaks >= 1 & reference_peaks <= N);

reference_peaks = sort(reference_peaks);


%% 11. ONE-TO-ONE PERFORMANCE EVALUATION

tolerance = round(0.150*Fs);

TP = 0;
FP = 0;
FN = 0;

matched_errors = [];

i = 1;
j = 1;

while i <= length(detected_peaks) && ...
        j <= length(reference_peaks)

    difference = detected_peaks(i)-reference_peaks(j);

    if abs(difference) <= tolerance

        TP = TP+1;

        matched_errors(end+1) = abs(difference);

        i = i+1;
        j = j+1;

    elseif difference < -tolerance

        FP = FP+1;
        i = i+1;

    else

        FN = FN+1;
        j = j+1;

    end
end

% Remaining unmatched detections
FP = FP + length(detected_peaks)-i+1;

% Remaining unmatched references
FN = FN + length(reference_peaks)-j+1;

Sensitivity = TP/(TP+FN)*100;

PositivePredictivity = TP/(TP+FP)*100;


%% 12. PERFORMANCE REPORT

fprintf('\n========== PERFORMANCE REPORT ==========\n');

fprintf('Reference peaks: %d\n',length(reference_peaks));
fprintf('Detected peaks: %d\n',length(detected_peaks));

fprintf('TP = %d\n',TP);
fprintf('FP = %d\n',FP);
fprintf('FN = %d\n',FN);

fprintf('Sensitivity = %.2f %%\n',Sensitivity);

fprintf('Positive Predictivity = %.2f %%\n', ...
    PositivePredictivity);

if ~isempty(matched_errors)

    fprintf('Mean timing error = %.2f ms\n', ...
        mean(matched_errors)/Fs*1000);

    fprintf('Maximum timing error = %.2f ms\n', ...
        max(matched_errors)/Fs*1000);

else

    fprintf('No matched peaks found.\n');

end


%% 13. PLOT DETECTED R PEAKS

figure('Name','Pan-Tompkins R Peak Detection');

plot(tm,ecg,'b');
hold on;

plot(tm(detected_peaks), ...
    ecg(detected_peaks),'ro', ...
    'MarkerSize',5,'LineWidth',1);

title('Pan-Tompkins R Peak Detection');
xlabel('Time (s)');
ylabel('Amplitude (mV)');

legend('ECG Signal','Detected R Peaks');
grid on;


%% 14. PLOT REFERENCE PEAKS

figure('Name','Reference R Peaks');

plot(tm,ecg,'b');
hold on;

plot(tm(reference_peaks), ...
    ecg(reference_peaks),'go', ...
    'MarkerSize',5,'LineWidth',1);

title('Reference ECG Annotations');
xlabel('Time (s)');
ylabel('Amplitude (mV)');

legend('ECG Signal','Reference Peaks');
grid on;


%% 15. OVERLAY DETECTED AND REFERENCE PEAKS

figure('Name','Detection vs Reference');

plot(tm,ecg,'b');
hold on;

plot(tm(reference_peaks), ...
    ecg(reference_peaks),'go', ...
    'MarkerSize',5);

plot(tm(detected_peaks), ...
    ecg(detected_peaks),'rx', ...
    'MarkerSize',6);

title('Detected vs Reference R Peaks');
xlabel('Time (s)');
ylabel('Amplitude (mV)');

legend('ECG','Reference','Detected');
grid on;

fprintf('\nAnalysis completed for record %s.\n',recordID);
%% 16. Detailed 10-second inspection

start_time = 100;
end_time = 110;

idx = tm >= start_time & tm <= end_time;

figure;

plot(tm(idx),ecg(idx),'b');
hold on;

ref_idx = reference_peaks/Fs >= start_time & ...
    reference_peaks/Fs <= end_time;

det_idx = detected_peaks/Fs >= start_time & ...
    detected_peaks/Fs <= end_time;

plot(reference_peaks(ref_idx)/Fs, ...
    ecg(reference_peaks(ref_idx)),'go');

plot(detected_peaks(det_idx)/Fs, ...
    ecg(detected_peaks(det_idx)),'rx');

title('10-second R Peak Verification');
xlabel('Time (s)');
ylabel('Amplitude (mV)');
legend('ECG','Reference','Detected');
grid on;
