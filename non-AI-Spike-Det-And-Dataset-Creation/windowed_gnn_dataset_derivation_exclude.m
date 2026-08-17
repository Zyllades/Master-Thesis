function windowed_gnn_dataset_derivation_exclude(patient_idx, paramTable)

    scriptDir = fileparts(mfilename('fullpath'));
    DBPath = fullfile(scriptDir, 'Data EEG SLFE');

    Montage = 4;
    SliceRecording = 'No';
    SliceDuration = 6;
    StartAnalysis = 0;

    ID = paramTable.PatientID{patient_idx};
    FileName = strtrim(paramTable.EDFFile{patient_idx});
    Duration = paramTable.RecordingTime_s_(patient_idx);

    safeName = erase(FileName, ".edf");

    % === Reload recording ONLY for signals, not detection ===
    Recordings = GetRecordings(DBPath, SliceRecording, SliceDuration, ...
                               {FileName}, StartAnalysis, Duration, Montage);
    Rec = Recordings(1);

    Fs = Rec.Fs;

    % === Load already detected spikes ===
    spikeDir = fullfile(scriptDir, "detected_spikes_db");
    spikeFile = fullfile(spikeDir, sprintf("%s_%s_spikes.mat", ID, safeName));

    if ~isfile(spikeFile)
        error("SpikeDB not found: %s", spikeFile);
    end

    load(spikeFile, "SpikeDB");

    % === Parameters for filtering ===
    DetectionParameters = struct();
    DetectionParameters.Fs = Fs;

    window_ms = 350;
    overlap = 0.3;

    window_size = round((window_ms/1000) * Fs);
    hop_size = round(window_size * (1 - overlap));

    NumDer = Rec.NumDerivation;

    % === Collect FILTERED signals ===
    signals = [];

    for d = 1:NumDer
        raw = GetData(Rec, 1, d, DetectionParameters);
        filt = Filter(raw, DetectionParameters);

        if d == 1
            T = length(filt);
            signals = zeros(T, NumDer);
        end

        signals(:,d) = filt(:);
    end

    % === Number of windows ===
    n_windows = floor((T - window_size) / hop_size) + 1;

    X = zeros(n_windows, window_size, NumDer);
    y = zeros(n_windows, NumDer);

    window_bounds_samples = zeros(n_windows, 2);
    window_bounds_ms = zeros(n_windows, 2);

    % === Build dataset ===
    for w = 1:n_windows

        win_start = (w-1)*hop_size + 1;
        win_end = win_start + window_size - 1;

        win_start_ms = (win_start - 1) * 1000 / Fs;
        win_end_ms = (win_end - 1) * 1000 / Fs;

        window_bounds_samples(w,:) = [win_start, win_end];
        window_bounds_ms(w,:) = [win_start_ms, win_end_ms];

        X(w,:,:) = signals(win_start:win_end, :);

        label = zeros(1, NumDer);

        discard_window = false;
        
        for d = 1:NumDer
        
            det = SpikeDB.DetPerDerivation{d};
        
            if ~isempty(det)
        
                for s = 1:size(det,1)
        
                    spike_beg = det(s,1);
                    spike_end = det(s,2);
        
                    spike_duration = spike_end - spike_beg;
        
                    overlap_beg = max(win_start_ms, spike_beg);
                    overlap_end = min(win_end_ms, spike_end);
        
                    overlap = max(0, overlap_end - overlap_beg);
        
                    overlap_ratio = overlap / spike_duration;
        
                    if overlap_ratio >= 0.7
                        label(d) = 1;
        
                    elseif overlap_ratio > 0.3
                        discard_window = true;
                        break
                    end
                end
            end
        
            if discard_window
                break
            end
        end
        
        if discard_window
            y(w,:) = -1;
        else
            y(w,:) = label;
        end
    end

    valid_windows = ~any(y == -1, 2);

    X = X(valid_windows,:,:);
    y = y(valid_windows,:);
    window_bounds_samples = window_bounds_samples(valid_windows,:);
    window_bounds_ms = window_bounds_ms(valid_windows,:);

    % === Save dataset ===
    outDir = fullfile(scriptDir, "windowed_gnn_dataset_derivation_exclude");

    if ~exist(outDir, "dir")
        mkdir(outDir);
    end

    safeNameOut = strrep(safeName, " ", "_");
    filename = sprintf("%s_%s_dataset.mat", ID, safeNameOut);

    save(fullfile(outDir, filename), ...
         "X", "y", "Fs", "window_size", "hop_size", ...
         "window_bounds_samples", "window_bounds_ms", ...
         "SpikeDB", "-v7.3");
    
    total_labels = numel(y);
    positive_labels = sum(y(:) == 1);
    negative_labels = sum(y(:) == 0);
    
    positive_ratio = positive_labels / total_labels;
    negative_ratio = negative_labels / total_labels;

    all_zero_windows = sum(all(y == 0, 2));
    all_zero_ratio = all_zero_windows / size(y,1);
    
    fprintf("All-zero windows: %d (%.4f%%)\n", ...
            all_zero_windows, 100*all_zero_ratio);
    
    fprintf("Positive labels: %d (%.4f%%)\n", ...
            positive_labels, 100*positive_ratio);
    
    fprintf("Negative labels: %d (%.4f%%)\n", ...
            negative_labels, 100*negative_ratio);

    fprintf("Dataset created for %s\n", ID);
    fprintf("Total windows: %d\n", size(X,1));

end