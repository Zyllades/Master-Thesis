function [Rec, Spikes, ID, FileName] = load_and_detect_spikes(patient_idx)
%LOAD_AND_DETECT_SPIKES Load an EEG recording and perform spike detection.
%
%   This function loads a single EEG recording according to the information
%   provided in "ConfigTableForAI.xlsx" and performs spike detection
%   independently for each EEG derivation.
%
%   Detection parameters are primarily obtained from the configuration
%   table. Optional derivation-specific parameter values can override the
%   default recording-level values for selected derivations.
%
%   Following detection, spike boundaries are adjusted and the resulting
%   spike timestamps are stored in a per-recording SpikeDB MAT-file.
%   Global spike statistics are also appended to an Excel file.
%
%   INPUT:
%       patient_idx - Row index of the recording in ConfigTableForAI.xlsx.
%
%   OUTPUTS:
%       Rec      - Loaded EEG recording structure.
%       Spikes   - Detected and adjusted spikes for all derivations.
%       ID       - Patient identifier.
%       FileName - EDF filename corresponding to the recording.


    %% Load configuration

    % Locate the EEG database and configuration file relative to this
    % MATLAB file to avoid machine-specific absolute paths.
    scriptDir = fileparts(mfilename('fullpath'));
    DBPath    = fullfile(scriptDir, 'Data EEG SLFE');
    paramFile = fullfile(scriptDir, 'ConfigTableForAI.xlsx');

    Montage = 4;
    SliceRecording = 'No';
    SliceDuration = 6;
    StartAnalysis = 0;

    paramTable = readtable(paramFile);

    % Ensure that the requested recording exists in the configuration table.
    if patient_idx > height(paramTable)
        error("Invalid patient index.");
    end


    %% Retrieve recording information

    ID = paramTable.PatientID{patient_idx};
    FileName = strtrim(paramTable.EDFFile{patient_idx});
    EDFPath = fullfile(DBPath, FileName);
    Duration = paramTable.RecordingTime_s_(patient_idx);

    % Stop execution if the configured EDF file cannot be found.
    if ~isfile(EDFPath)
        error("EEG file not found: %s", FileName);
    end


    %% Load EEG recording

    % Load the recording before defining the detection parameters so that
    % the true sampling frequency can be obtained directly from the EDF.
    Recordings = GetRecordings( ...
        DBPath, SliceRecording, SliceDuration, ...
        {FileName}, StartAnalysis, Duration, Montage);

    Rec = Recordings(1);


    %% Configure spike detection parameters

    DetectionParameters = struct();

    % Use the sampling frequency obtained from the loaded recording.
    DetectionParameters.Fs = Rec.Fs;
    DetectionParameters.WindowLength = 300;  % Detection window length in ms

    % Read the default recording-level detection parameters.
    baseGenericCrossCorrThresh = paramTable.GenericCrossCorrThresh(patient_idx);

    baseGenericFeaturesThresh = paramTable.GenericFeaturesThresh(patient_idx);

    baseGenericTemplateAmplitude = paramTable.GenericTemplateAmplitude(patient_idx);

    basePatientSpecificCrossCorrThresh = paramTable.PatientSpecificCrossCorrThresh(patient_idx);

    basePatientSpecificFeaturesThresh = paramTable.PatientSpecificFeaturesThresh(patient_idx);


    %% Resolve optional derivation-specific parameters

    % Individual derivations may use parameter values different from the
    % recording-level defaults. If no override is specified, the default
    % value is retained for that derivation.

    genericCrossCorrByDerivation = get_derivation_parameter_values( ...
        get_optional_config_string( ...
            paramTable, "GenericCrossCorrThreshDerivations", patient_idx), ...
        Rec.PositiveElectrodes, ...
        Rec.NegativeElectrodes, ...
        baseGenericCrossCorrThresh, ...
        "GenericCrossCorrThreshDerivations");

    genericFeaturesByDerivation = get_derivation_parameter_values( ...
        get_optional_config_string( ...
            paramTable, "GenericFeaturesThreshDerivations", patient_idx), ...
        Rec.PositiveElectrodes, ...
        Rec.NegativeElectrodes, ...
        baseGenericFeaturesThresh, ...
        "GenericFeaturesThreshDerivations");

    genericAmplitudeByDerivation = get_derivation_parameter_values( ...
        get_optional_config_string( ...
            paramTable, "GenericTemplateAmplitudeDerivations", patient_idx), ...
        Rec.PositiveElectrodes, ...
        Rec.NegativeElectrodes, ...
        baseGenericTemplateAmplitude, ...
        "GenericTemplateAmplitudeDerivations");

    % Support configuration files that use the previous column name for
    % derivation-specific template amplitude values.
    if all(genericAmplitudeByDerivation == baseGenericTemplateAmplitude)

        genericAmplitudeByDerivation = get_derivation_parameter_values( ...
            get_optional_config_string( ...
                paramTable, "ReducedAmplitudeDerivations", patient_idx), ...
            Rec.PositiveElectrodes, ...
            Rec.NegativeElectrodes, ...
            baseGenericTemplateAmplitude, ...
            "ReducedAmplitudeDerivations");
    end

    patientSpecificCrossCorrByDerivation = ...
        get_derivation_parameter_values( ...
            get_optional_config_string( ...
                paramTable, ...
                "PatientSpecificCrossCorrThreshDerivations", ...
                patient_idx), ...
            Rec.PositiveElectrodes, ...
            Rec.NegativeElectrodes, ...
            basePatientSpecificCrossCorrThresh, ...
            "PatientSpecificCrossCorrThreshDerivations");

    patientSpecificFeaturesByDerivation = ...
        get_derivation_parameter_values( ...
            get_optional_config_string( ...
                paramTable, ...
                "PatientSpecificFeaturesThreshDerivations", ...
                patient_idx), ...
            Rec.PositiveElectrodes, ...
            Rec.NegativeElectrodes, ...
            basePatientSpecificFeaturesThresh, ...
            "PatientSpecificFeaturesThreshDerivations");


    %% Set common detection parameters

    DetectionParameters.GenericCrossCorrThresh = baseGenericCrossCorrThresh;

    DetectionParameters.GenericFeaturesThresh = baseGenericFeaturesThresh;

    DetectionParameters.GenericTemplateAmplitude = baseGenericTemplateAmplitude;

    DetectionParameters.PatientSpecificCrossCorrThresh = basePatientSpecificCrossCorrThresh;

    DetectionParameters.PatientSpecificFeaturesThresh = basePatientSpecificFeaturesThresh;

    DetectionParameters.PatientSpecificMinimumSWI = 0.1;

    DetectionParameters.ClusterSelectionThresh = 0.05;

    DetectionParameters.MinimumDistance2Spikes = paramTable.MinimumDistance2Spikes(patient_idx);


    %% Perform spike detection for each derivation

    SpecificSpikes = struct();

    for d = 1:Rec.NumDerivation

        % Apply derivation-specific values where configured; otherwise,
        % these arrays contain the corresponding recording-level defaults.
        DetectionParameters.GenericCrossCorrThresh = genericCrossCorrByDerivation(d);

        DetectionParameters.GenericFeaturesThresh = genericFeaturesByDerivation(d);

        DetectionParameters.GenericTemplateAmplitude = genericAmplitudeByDerivation(d);

        DetectionParameters.PatientSpecificCrossCorrThresh = patientSpecificCrossCorrByDerivation(d);

        DetectionParameters.PatientSpecificFeaturesThresh = patientSpecificFeaturesByDerivation(d);


        % Report the parameters used for the current derivation. This is
        % retained as useful processing information rather than debugging.
        fprintf(['d=%d | %s - %s | GenericCrossCorr=%.3f | ' ...
                 'GenericFeatures=%.3f | ' ...
                 'GenericTemplateAmplitude=%.3f | ' ...
                 'PatientSpecificCrossCorr=%.3f | ' ...
                 'PatientSpecificFeatures=%.3f\n'], ...
                 d, ...
                 Rec.PositiveElectrodes(d), ...
                 Rec.NegativeElectrodes(d), ...
                 DetectionParameters.GenericCrossCorrThresh, ...
                 DetectionParameters.GenericFeaturesThresh, ...
                 DetectionParameters.GenericTemplateAmplitude, ...
                 DetectionParameters.PatientSpecificCrossCorrThresh, ...
                 DetectionParameters.PatientSpecificFeaturesThresh);


        % Perform generic spike detection for the current derivation.
        % Detection timestamps are represented in milliseconds.
        GenDetectedSpikes = ...
            GenericDetection(Rec, DetectionParameters, d);

        % Calculate statistics for the generic detections.
        StatGenDet = SingleDerStats(GenDetectedSpikes, Rec);


        % If the generic detections exceed the minimum SWI criterion,
        % perform patient-specific detection using clusters derived from
        % the generic detections. Otherwise, retain the generic detections.
        if StatGenDet.SWI > ...
                DetectionParameters.PatientSpecificMinimumSWI

            Clusters = ClustersFromDetect( ...
                DetectionParameters.ClusterSelectionThresh, ...
                GenDetectedSpikes);

            SpecificSpikes(d).Epoch = ...
                SecDetFromClusters( ...
                    Clusters, Rec, DetectionParameters, d);

        else
            SpecificSpikes(d).Epoch = GenDetectedSpikes.Epoch;
        end
    end


    %% Adjust detected spike boundaries

    Spikes = SpecificSpikes;

    % Apply the final beginning/end adjustment to detected spike intervals.
    Spikes = BegEndSpikeAdujstment( ...
        SpecificSpikes, Rec, DetectionParameters);


    %% Calculate global spike statistics

    [StatOut, TimeLineSWI] = ...
        GlobalStats(Spikes, Recordings(1), DetectionParameters);

    disp("Stats:");
    disp(StatOut);


    %% Save per-recording spike timestamp database

    outDir = fullfile(scriptDir, "detected_spikes_db");

    if ~exist(outDir, "dir")
        mkdir(outDir);
    end

    % Store recording metadata together with the final spike timestamps.
    SpikeDB = struct();

    SpikeDB.PatientID = ID;
    SpikeDB.EDFFile   = FileName;
    SpikeDB.Fs        = Rec.Fs;
    SpikeDB.StartTime = Rec.StartTime;
    SpikeDB.EndTime   = Rec.EndTime;

    SpikeDB.PositiveElectrodes = Rec.PositiveElectrodes;
    SpikeDB.NegativeElectrodes = Rec.NegativeElectrodes;

    % Store one [beginning, end] timestamp matrix per derivation.
    % Spike boundaries are expressed in milliseconds.
    SpikeDB.DetPerDerivation = cell(Rec.NumDerivation, 1);

    for d = 1:Rec.NumDerivation

        if isfield(Spikes(d).Epoch, "Det") && ...
                ~isempty(Spikes(d).Epoch.Det)

            SpikeDB.DetPerDerivation{d} = Spikes(d).Epoch.Det;

        else
            % Preserve an empty two-column matrix when no spikes were
            % detected for the derivation.
            SpikeDB.DetPerDerivation{d} = zeros(0,2);
        end
    end

    safeName = erase(FileName, ".edf");

    save( ...
        fullfile( ...
            outDir, ...
            sprintf("%s_%s_spikes.mat", ID, safeName)), ...
        "SpikeDB");


    %% Append global statistics to Excel

    statsFile = fullfile(scriptDir, "global_spike_stats.xlsx");

    newRow = table( ...
        string(ID), ...
        string(FileName), ...
        StatOut.GlobalSWI, ...
        StatOut.GlobalSWIG, ...
        StatOut.SWF, ...
        'VariableNames', ...
        {'PatientID', 'EDFFile', 'SWI', 'SWIG', 'SWF'} ...
    );

    % Preserve previously calculated statistics and append the current
    % recording as a new row.
    if isfile(statsFile)
        oldTable = readtable(statsFile);
        statsTable = [oldTable; newRow];
    else
        statsTable = newRow;
    end


    %% Sort statistics by numeric patient identifier

    % Extract the numeric component of each patient identifier before
    % sorting. This prevents lexical ordering such as:
    % Pat #1, Pat #10, Pat #2.
    patientNumber = str2double( ...
        regexp( ...
            string(statsTable.PatientID), ...
            '\d+', ...
            'match', ...
            'once') ...
    );

    [~, sortIdx] = sort(patientNumber);
    statsTable = statsTable(sortIdx, :);

    writetable(statsTable, statsFile);

    fprintf( ...
        "Saved global stats for patient %s to %s\n", ...
        ID, statsFile);

    fprintf( ...
        "Saved spike timestamps for patient: %s\n", ID);

end


function selectionStr = get_optional_config_string( ...
    paramTable, columnName, patient_idx)
%GET_OPTIONAL_CONFIG_STRING Read an optional configuration-table value.
%
%   Returns the value contained in the requested configuration column for
%   the selected recording. If the column does not exist, an empty string
%   is returned. This allows optional configuration parameters to be used
%   without requiring every configuration file to contain the column.

    selectionStr = "";

    if ismember(columnName, paramTable.Properties.VariableNames)
        selectionStr = string(paramTable.(columnName)(patient_idx));
    end

end


function parameterValues = get_derivation_parameter_values( ...
    selectionStr, positiveElectrodes, negativeElectrodes, ...
    defaultValue, columnName)
%GET_DERIVATION_PARAMETER_VALUES Resolve per-derivation parameter values.
%
%   Creates one parameter value for each EEG derivation. All derivations
%   initially receive the recording-level default value. Values specified
%   in selectionStr then override the default for matching derivations.
%
%   Supported entry formats include:
%
%       Fp1=25
%       Fp1:25
%       Fp1 - AVG=25
%
%   Multiple overrides can be separated by commas. "KEEP", "NONE", an
%   empty value, or a missing value leaves all derivations at the default.
%
%   Electrode-name comparisons are case-insensitive and ignore the
%   conventional "EEG " prefix.


    %% Initialize all derivations with the default value

    nDer = numel(positiveElectrodes);
    parameterValues = repmat(defaultValue, nDer, 1);

    if ismissing(selectionStr) || ...
            strlength(strtrim(selectionStr)) == 0
        return
    end

    selectionStr = strtrim(string(selectionStr));

    if upper(selectionStr) == "KEEP" || ...
            upper(selectionStr) == "NONE"
        return
    end


    %% Normalize available derivation names

    posNames = normalize_derivation_name(positiveElectrodes);
    negNames = normalize_derivation_name(negativeElectrodes);

    fullNames = posNames + " - " + negNames;


    %% Parse derivation-specific parameter entries

    entries = split(selectionStr, ",");
    entries = strtrim(entries);
    entries = entries(strlength(entries) > 0);

    for i = 1:numel(entries)

        entry = string(entries(i));

        % Accept either "=" or ":" between the derivation name and value.
        if contains(entry, "=")
            parts = split(entry, "=");

        elseif contains(entry, ":")
            parts = split(entry, ":");

        else
            warning( ...
                "Ignoring entry '%s' in %s. " + ...
                "Expected format like Fp1=25.", ...
                entry, columnName);
            continue
        end

        if numel(parts) < 2
            warning( ...
                "Ignoring entry '%s' in %s. " + ...
                "Expected format like Fp1=25.", ...
                entry, columnName);
            continue
        end

        requestedName = ...
            normalize_derivation_name(strtrim(parts(1)));

        value = str2double(strtrim(parts(2)));

        % Ignore malformed entries whose parameter value is not numeric.
        if isnan(value)
            warning( ...
                "Ignoring entry '%s' in %s. Value must be numeric.", ...
                entry, columnName);
            continue
        end


        %% Match requested derivation

        % First allow the short positive-electrode notation, e.g. Fp1.
        idx = find(posNames == requestedName);

        % If necessary, attempt matching using the complete derivation
        % notation, e.g. "Fp1 - AVG".
        if isempty(idx)
            idx = find(fullNames == requestedName);
        end

        if isempty(idx)
            warning( ...
                "No derivation matched '%s' in %s.", ...
                requestedName, columnName);
            continue
        end

        % Override the default value for the matching derivation(s).
        parameterValues(idx) = value;
    end

end


function names = normalize_derivation_name(names)
%NORMALIZE_DERIVATION_NAME Standardize EEG derivation names for comparison.
%
%   Converts derivation names to uppercase, removes the conventional
%   "EEG " prefix, and removes surrounding whitespace.

    names = upper(string(names));
    names = erase(names, "EEG ");
    names = strtrim(names);

end