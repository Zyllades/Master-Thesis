function build_windowed_gnn_dataset_derivation_exclude()

    scriptDir = fileparts(mfilename('fullpath'));
    paramFile = fullfile(scriptDir, 'ConfigTableForAI.xlsx');

    paramTable = readtable(paramFile);

    % Keep only sleep recordings
    paramTable = paramTable(paramTable.RecordingTime_s_ == 600, :);

    % Keep only recordings with EMPTY Exclude_electrode
    paramTable = paramTable(ismissing(paramTable.Exclude_electrode), :);

    N_recordings = height(paramTable);

    fprintf("Building derivation-wise GNN dataset from saved detections, exclude-empty only\n\n");

    for p = 1:N_recordings

        ID = paramTable.PatientID{p};
        FileName = strtrim(paramTable.EDFFile{p});

        fprintf("Processing recording %d / %d: %s - %s\n", ...
                p, N_recordings, ID, FileName);

        try
            windowed_gnn_dataset_derivation_exclude(p, paramTable);

        catch ME
            fprintf("Error processing recording %d: %s - %s\n", ...
                    p, ID, FileName);
            disp(ME.message);
        end
    end

    fprintf("\nDataset creation finished\n");
end