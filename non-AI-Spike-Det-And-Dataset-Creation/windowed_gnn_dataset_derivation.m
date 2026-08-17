function windowed_gnn_dataset_derivation(patient_idx, paramTable)
%WINDOWED_GNN_DATASET_DERIVATION Create a windowed EEG dataset for GNN training.
%
%   This function generates a window-based dataset from an EEG recording.
%   Each EEG derivation is treated separately for labeling, allowing every
%   window to contain a binary label for each derivation.
%
%   The EEG signals are first loaded and filtered. Previously detected
%   epileptiform spikes are then loaded from the corresponding SpikeDB file.
%   The continuous recording is divided into overlapping 500 ms windows.
%
%   For each window and derivation:
%       1 - a spike is sufficiently represented in the window
%       0 - no qualifying spike is present
%
%   Windows containing ambiguous spike fragments at their boundaries are
%   discarded. Derivations marked for exclusion in the parameter table are
%   retained in the dataset structure but their signals and labels are set
%   to zero.
%
%   INPUTS:
%       patient_idx - Row index of the recording in paramTable.
%       paramTable  - Table containing recording metadata, including
%                     patient ID, EDF filename, recording duration, and
%                     optionally the derivations to exclude.
%
%   OUTPUT:
%       The generated dataset is saved as a MAT-file containing:
%           X                     - Windowed EEG signals
%           y                     - Binary labels per window/derivation
%           Fs                    - Sampling frequency
%           window_size           - Window length in samples
%           hop_size              - Step between consecutive windows
%           window_bounds_samples - Window boundaries in samples
%           window_bounds_ms      - Window boundaries in milliseconds
%           positive_windows      - Metadata for positive window/derivation pairs
%           SpikeDB               - Original spike detection structure
%
%   NOTE:
%       This function assumes that spike detection has already been
%       performed and stored in the "detected_spikes_db" directory.


    %% Recording configuration

    % Locate the EEG database relative to this MATLAB file so that the
    % function does not depend on an absolute machine-specific path.
    scriptDir = fileparts(mfilename('fullpath'));
    DBPath = fullfile(scriptDir, 'Data EEG SLFE');

    % Parameters used when loading the EEG recording.
    Montage = 4;
    SliceRecording = 'No';
    SliceDuration = 6;
    StartAnalysis = 0;


    %% Retrieve recording information

    ID = paramTable.PatientID{patient_idx};
    FileName = strtrim(paramTable.EDFFile{patient_idx});
    Duration = paramTable.RecordingTime_s_(patient_idx);

    % Remove the EDF extension for use in generated filenames.
    safeName = erase(FileName, ".edf");


    %% Load EEG recording

    % Reload the recording only to obtain the EEG signals. Spike detection
    % is not repeated here; previously generated detections are loaded below.
    Recordings = GetRecordings(DBPath, SliceRecording, SliceDuration, ...
                               {FileName}, StartAnalysis, Duration, Montage);

    Rec = Recordings(1);
    Fs = Rec.Fs;


    %% Load previously detected spikes

    spikeDir = fullfile(scriptDir, "detected_spikes_db");
    spikeFile = fullfile(spikeDir, sprintf("%s_%s_spikes.mat", ID, safeName));

    if ~isfile(spikeFile)
        error("SpikeDB not found: %s", spikeFile);
    end

    load(spikeFile, "SpikeDB");


    %% Windowing and filtering parameters

    % Filtering functions require the sampling frequency through the
    % DetectionParameters structure.
    DetectionParameters = struct();
    DetectionParameters.Fs = Fs;

    % EEG is segmented into 500 ms windows with 50% overlap.
    window_ms = 500;
    window_overlap = 0.5;

    window_size = round((window_ms/1000) * Fs);
    hop_size = round(window_size * (1 - window_overlap));

    NumDer = Rec.NumDerivation;


    %% Determine derivations to exclude

    % The optional "Exclude_electrode" column specifies derivations that
    % should not contribute to the dataset. The helper function converts
    % the textual specification into derivation indices.
    excludeStr = "";

    if ismember("Exclude_electrode", paramTable.Properties.VariableNames)
        excludeStr = string(paramTable.Exclude_electrode(patient_idx));
    end

    excludeIdx = get_excluded_derivations( ...
        excludeStr, Rec.PositiveElectrodes);


    %% Load and filter all EEG derivations

    % Construct a [samples x derivations] matrix containing the filtered
    % EEG signals.
    signals = [];

    for d = 1:NumDer

        raw = GetData(Rec, 1, d, DetectionParameters);
        filt = Filter(raw, DetectionParameters);

        % Preallocate the complete signal matrix after the length of the
        % first filtered derivation is known.
        if d == 1
            T = length(filt);
            signals = zeros(T, NumDer);
        end

        signals(:,d) = filt(:);
    end


    %% Remove excluded derivations

    % Excluded derivations remain present so that all recordings retain the
    % same dimensional structure, but their signal values are set to zero.
    if ~isempty(excludeIdx)
        signals(:, excludeIdx) = 0;
    end


    %% Preallocate windowed dataset

    % Calculate the number of complete windows that fit in the recording.
    n_windows = floor((T - window_size) / hop_size) + 1;

    % X dimensions: [windows x samples-per-window x derivations]
    % y dimensions: [windows x derivations]
    X = zeros(n_windows, window_size, NumDer);
    y = zeros(n_windows, NumDer);

    % Store window positions in both samples and milliseconds for later
    % inspection and correspondence with spike detections.
    window_bounds_samples = zeros(n_windows, 2);
    window_bounds_ms = zeros(n_windows, 2);


    %% Generate windows and derivation-level labels

    % DetPerDerivation contains the detected spike intervals for each
    % derivation. Spike boundaries are expressed in milliseconds.
    detections = SpikeDB.DetPerDerivation;

    for w = 1:n_windows

        % Determine the current window boundaries in samples.
        win_start = (w-1)*hop_size + 1;
        win_end = win_start + window_size - 1;

        % Convert the boundaries to milliseconds so they can be compared
        % directly with the spike detection intervals.
        win_start_ms = (win_start - 1) * 1000 / Fs;
        win_end_ms = (win_end - 1) * 1000 / Fs;

        window_bounds_samples(w,:) = [win_start, win_end];
        window_bounds_ms(w,:) = [win_start_ms, win_end_ms];

        % Extract the EEG data belonging to the current window.
        X(w,:,:) = signals(win_start:win_end, :);

        % Initialize all derivation labels as negative.
        label = zeros(1, NumDer);

        % This flag identifies windows containing ambiguous spike fragments
        % that should be removed from the final dataset.
        discard_window = false;


        %% Assign labels independently to each derivation

        for d = 1:NumDer

            % Excluded derivations are always assigned a negative label.
            if ismember(d, excludeIdx)
                label(d) = 0;
                continue
            end

            det = detections{d};

            if ~isempty(det)

                has_full_spike = false;
                partial_edge_spike = false;

                % Consider only spikes whose intervals overlap the current
                % window. This avoids evaluating unrelated detections.
                candidate_spikes = find( ...
                    det(:,2) >= win_start_ms & ...
                    det(:,1) <= win_end_ms);

                for s_idx = 1:numel(candidate_spikes)

                    s = candidate_spikes(s_idx);

                    spike_beg = det(s,1);
                    spike_end = det(s,2);

                    spike_duration = spike_end - spike_beg;


                    % A spike located completely inside the window gives a
                    % positive label for this derivation.
                    if spike_beg >= win_start_ms && ...
                       spike_end <= win_end_ms

                        has_full_spike = true;
                        label(d) = 1;
                        continue
                    end


                    % For spikes crossing a window boundary, calculate the
                    % fraction of the complete spike contained in the window.
                    overlap_beg = max(win_start_ms, spike_beg);
                    overlap_end = min(win_end_ms, spike_end);

                    spike_overlap = max(0, overlap_end - overlap_beg);

                    overlap_ratio = spike_overlap / spike_duration;


                    % At least 70% of the spike inside the window is
                    % considered sufficient for a positive label.
                    if overlap_ratio >= 0.7
                        label(d) = 1;

                    % Spikes with 30-70% overlap are treated as ambiguous
                    % boundary cases. These windows are discarded unless a
                    % complete spike is also present in the same derivation.
                    elseif overlap_ratio > 0.3
                        partial_edge_spike = true;
                    end
                end


                % Remove windows dominated by an ambiguous partial spike
                % when no complete spike is available to justify the label.
                if partial_edge_spike && ~has_full_spike
                    discard_window = true;
                    break
                end
            end

            if discard_window
                break
            end
        end


        % Temporarily mark discarded windows with -1. They are removed
        % after all windows have been processed.
        if discard_window
            y(w,:) = -1;
        else
            y(w,:) = label;
        end
    end


    %% Remove ambiguous windows

    % A valid window must not contain the temporary -1 discard marker.
    valid_windows = ~any(y == -1, 2);

    X = X(valid_windows,:,:);
    y = y(valid_windows,:);

    window_bounds_samples = window_bounds_samples(valid_windows,:);
    window_bounds_ms = window_bounds_ms(valid_windows,:);


    %% Store metadata for positive examples

    % Each row identifies one positive window-derivation pair. A single
    % window may therefore appear multiple times if spikes are present in
    % more than one derivation.
    [positive_window_idx, positive_derivation_idx] = find(y == 1);

    positive_window_bounds_ms = ...
        window_bounds_ms(positive_window_idx,:);

    positive_window_bounds_samples = ...
        window_bounds_samples(positive_window_idx,:);

    positive_windows = table( ...
        positive_window_idx, ...
        positive_derivation_idx, ...
        positive_window_bounds_samples(:,1), ...
        positive_window_bounds_samples(:,2), ...
        positive_window_bounds_ms(:,1), ...
        positive_window_bounds_ms(:,2), ...
        'VariableNames', { ...
            'WindowIndex', ...
            'DerivationIndex', ...
            'StartSample', ...
            'EndSample', ...
            'Start_ms', ...
            'End_ms'});


    %% Enforce exclusion mask

    % As a final safeguard, ensure excluded derivations contain neither EEG
    % information nor positive labels in the saved dataset.
    if ~isempty(excludeIdx)
        X(:,:,excludeIdx) = 0;
        y(:,excludeIdx) = 0;
    end


    %% Save generated dataset

    outDir = fullfile(scriptDir, "windowed_gnn_dataset_derivation");

    if ~exist(outDir, "dir")
        mkdir(outDir);
    end

    % Replace spaces to obtain a filesystem-friendly output filename.
    safeNameOut = strrep(safeName, " ", "_");
    filename = sprintf("%s_%s_dataset.mat", ID, safeNameOut);

    % Version 7.3 is used because the generated EEG arrays may be large.
    save(fullfile(outDir, filename), ...
         "X", "y", "Fs", "window_size", "hop_size", ...
         "window_bounds_samples", "window_bounds_ms", ...
         "positive_windows", "SpikeDB", "-v7.3");


    %% Report dataset statistics

    total_labels = numel(y);
    positive_labels = sum(y(:) == 1);
    negative_labels = sum(y(:) == 0);

    positive_ratio = positive_labels / total_labels;
    negative_ratio = negative_labels / total_labels;

    % Count windows in which no derivation contains a positive label.
    all_zero_windows = sum(all(y == 0, 2));
    all_zero_ratio = all_zero_windows / size(y,1);

    fprintf("Excluded derivations: ");
    disp(excludeIdx);

    fprintf("All-zero windows: %d (%.4f%%)\n", ...
            all_zero_windows, 100*all_zero_ratio);

    fprintf("Positive labels: %d (%.4f%%)\n", ...
            positive_labels, 100*positive_ratio);

    fprintf("Negative labels: %d (%.4f%%)\n", ...
            negative_labels, 100*negative_ratio);

    fprintf("Dataset created for %s\n", ID);
    fprintf("Total windows: %d\n", size(X,1));

end


function excludeIdx = get_excluded_derivations(excludeStr, derivationNames)
%GET_EXCLUDED_DERIVATIONS Convert an exclusion specification to indices.
%
%   excludeIdx = GET_EXCLUDED_DERIVATIONS(excludeStr, derivationNames)
%   returns the indices of EEG derivations that should be excluded.
%
%   Supported specifications:
%
%       "" or missing
%           No derivations are excluded.
%
%       "KEEP"
%           All derivations are retained.
%
%       "Fp1,Fp2,..."
%           The listed derivations are excluded.
%
%       "ALL_EXCEPT:Fp1,Fp2,..."
%           All derivations except the listed ones are excluded.
%
%   The "EEG " prefix and differences in letter case are ignored when
%   comparing derivation names.


    excludeIdx = [];


    %% Handle empty exclusion specification

    if ismissing(excludeStr) || strlength(strtrim(excludeStr)) == 0
        return
    end

    excludeStr = strtrim(string(excludeStr));

    % "KEEP" explicitly indicates that no derivations should be excluded.
    if upper(excludeStr) == "KEEP"
        return
    end


    %% Normalize derivation names

    % Remove the conventional "EEG " prefix and convert names to uppercase
    % to make matching independent of formatting and letter case.
    names = upper(erase(string(derivationNames), "EEG "));
    names = strtrim(names);

    excludeUpper = upper(excludeStr);


    %% Handle ALL_EXCEPT specification

    if startsWith(excludeUpper, "ALL_EXCEPT:")

        keepPart = extractAfter(excludeUpper, "ALL_EXCEPT:");
        keepNames = split(keepPart, ",");
        keepNames = strtrim(keepNames);

        % Exclude every derivation that is not explicitly listed.
        excludeIdx = find(~ismember(names, keepNames));
        return
    end


    %% Handle explicit exclusion list

    badNames = split(excludeUpper, ",");
    badNames = strtrim(badNames);

    % Return indices corresponding to the listed derivation names.
    excludeIdx = find(ismember(names, badNames));

end