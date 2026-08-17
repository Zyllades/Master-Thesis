function Recordings = GetRecordings(DBPath, SliceRecording, SliceDuration, Recordinglist, StartAnalysis, AnalysisDuration, Montage)

Recordings(size(Recordinglist,1)) = struct();

for NumRec = 1:size(Recordinglist,1)

    % ==========================
    % Montage definition
    % ==========================
    if Montage == 1
        Recordings(NumRec).PositiveElectrodes = ["EEG Fp1";"EEG F7";"EEG T3";"EEG T5";"EEG Fp1";"EEG F3";"EEG C3";"EEG P3";"EEG Fp2";"EEG F8";"EEG T4";"EEG T6";"EEG Fp2";"EEG F4";"EEG C4";"EEG P4"];
        Recordings(NumRec).NegativeElectrodes = ["EEG F7";"EEG T3";"EEG T5";"EEG O1";"EEG F3";"EEG C3";"EEG P3";"EEG O1";"EEG F8";"EEG T4";"EEG T6";"EEG O2";"EEG F4";"EEG C4";"EEG P4";"EEG O2"];

    elseif Montage == 2
        Recordings(NumRec).PositiveElectrodes = ["EEG Fp1";"EEG F7";"EEG F3";"EEG Fz";"EEG F4";"EEG T3";"EEG C3";"EEG Cz";"EEG C4";"EEG T5";"EEG P3";"EEG Pz";"EEG P4";"EEG O1"];
        Recordings(NumRec).NegativeElectrodes = ["EEG Fp2";"EEG F3";"EEG Fz";"EEG F4";"EEG F8";"EEG C3";"EEG Cz";"EEG C4";"EEG T4";"EEG P3";"EEG Pz";"EEG P4";"EEG T6";"EEG O2"];

    elseif Montage == 3
        Recordings(NumRec).PositiveElectrodes = ["EEG Fp1";"EEG F3";"EEG C3";"EEG P3";"EEG O1";"EEG F7";"EEG T3";"EEG T5";"EEG Fz";"EEG Cz";"EEG Pz";"EEG Fp2";"EEG F4";"EEG C4";"EEG P4";"EEG O2";"EEG F8";"EEG T4";"EEG T6"];
        Recordings(NumRec).NegativeElectrodes = ["EEG A1";"EEG A1";"EEG A1";"EEG A1";"EEG A1";"EEG A1";"EEG A1";"EEG A1";"EEG A1";"EEG A1";"EEG A1";"EEG A2";"EEG A2";"EEG A2";"EEG A2";"EEG A2";"EEG A2";"EEG A2";"EEG A2"];

    elseif Montage == 4
        AvgMontageElectrodes = ["EEG Fp1";"EEG F3";"EEG C3";"EEG P3";"EEG O1"; ...
                                "EEG F7";"EEG T3";"EEG T5";"EEG Fz";"EEG Cz";"EEG Pz"; ...
                                "EEG Fp2";"EEG F4";"EEG C4";"EEG P4";"EEG O2"; ...
                                "EEG F8";"EEG T4";"EEG T6"];

        Recordings(NumRec).PositiveElectrodes = AvgMontageElectrodes;
        Recordings(NumRec).NegativeElectrodes = repmat("EEG AVG", size(AvgMontageElectrodes));
    end

    Recordings(NumRec).NumDerivation = length(Recordings(NumRec).PositiveElectrodes(:,1));

    % ==========================
    % Real EDF electrodes only
    % ==========================
    if Montage == 4
        Electrodes = unique(Recordings(NumRec).PositiveElectrodes, 'rows');
    else
        Electrodes = unique([Recordings(NumRec).PositiveElectrodes; ...
                             Recordings(NumRec).NegativeElectrodes], 'rows');
    end

    Recordings(NumRec).ElectrodesDictionary = dictionary(Electrodes, (1:size(Electrodes,1))');

    % ==========================
    % File information
    % ==========================
    fname = fullfile(DBPath, strtrim(Recordinglist{NumRec}));
    Recordings(NumRec).Name = Recordinglist{NumRec};

    if ~isfile(fname)
        warning('Fichier EDF introuvable : %s. Enregistrement saute.', fname);
        for Elec = 1:length(Electrodes)
            Recordings(NumRec).Data(Elec,:) = {[]};
        end
        continue;
    end

    % ==========================
    % Data reading
    % ==========================
    if ~(mod(AnalysisDuration,20) == 0)
        AnalysisDuration = AnalysisDuration + (20 - mod(AnalysisDuration,20));
    end

    EndOfAnalysis = StartAnalysis + AnalysisDuration;

    for Elec = 1:length(Electrodes)
        [x, Fs, SDate, STime, ~, ~, Cal, Off, ~, N] = ...
            Readedf(fname, Electrodes(Elec), StartAnalysis, EndOfAnalysis);

        Recordings(NumRec).Data(Elec,:) = num2cell(x);
    end

    rawMat = cell2mat(Recordings(NumRec).Data);   % [nElectrodes x T]

    % ==========================
    % Add virtual EEG AVG channel for montage 4
    % ==========================
    if Montage == 4
        avgSig = mean(rawMat, 1);

        rawMat = [rawMat; avgSig];
        Recordings(NumRec).Data(end+1,:) = num2cell(avgSig);

        ElectrodesWithAvg = [Electrodes; "EEG AVG"];
        Recordings(NumRec).ElectrodesDictionary = dictionary( ...
            ElectrodesWithAvg, (1:size(ElectrodesWithAvg,1))');
    end

    % ==========================
    % Build derivation signals
    % ==========================
    Recordings(NumRec).DerivationData = cell(Recordings(NumRec).NumDerivation, 1);

    for d = 1:Recordings(NumRec).NumDerivation
        posName = Recordings(NumRec).PositiveElectrodes(d);
        negName = Recordings(NumRec).NegativeElectrodes(d);

        posIdx = Recordings(NumRec).ElectrodesDictionary(posName);
        negIdx = Recordings(NumRec).ElectrodesDictionary(negName);

        Recordings(NumRec).DerivationData{d} = ...
            (rawMat(posIdx,:) - rawMat(negIdx,:))';
    end

    % ==========================
    % Recording metadata
    % ==========================
    if EndOfAnalysis > N
        AnalysisDuration = N - StartAnalysis;
    end

    Recordings(NumRec).AnalysisDuration = AnalysisDuration;
    Recordings(NumRec).Fs = Fs;
    Recordings(NumRec).Cal = Cal;
    Recordings(NumRec).Off = Off;

    % ==========================
    % Times
    % ==========================
    StartTimeRec = [[SDate(1:6) '20' SDate(7:8)] ' ' ...
                    [STime(1:2) ':' STime(4:5) ':' STime(7:8)]];

    Recordings(NumRec).StartTime = datetime(StartTimeRec, ...
        'InputFormat', 'dd.MM.yyyy HH:mm:ss') + seconds(StartAnalysis);

    Recordings(NumRec).EndTime = Recordings(NumRec).StartTime + seconds(AnalysisDuration);

    % ==========================
    % Epochs
    % ==========================
    if (AnalysisDuration > SliceDuration*60) && strcmp(SliceRecording,'Yes')

        for i = 1:floor(AnalysisDuration/(SliceDuration*60))
            Recordings(NumRec).StartAnalysis(i) = (i-1)*SliceDuration*60;
            Recordings(NumRec).EndAnalysis(i) = i*SliceDuration*60;
        end

        if (AnalysisDuration/(SliceDuration*60) > floor(AnalysisDuration/(SliceDuration*60)))
            Recordings(NumRec).EndAnalysis(length(Recordings(NumRec).EndAnalysis)+1) = AnalysisDuration;
            Recordings(NumRec).StartAnalysis(length(Recordings(NumRec).StartAnalysis)+1) = ...
                Recordings(NumRec).EndAnalysis(length(Recordings(NumRec).EndAnalysis)-1);
        end

    else
        Recordings(NumRec).StartAnalysis = 0;
        Recordings(NumRec).EndAnalysis = AnalysisDuration;
    end

    Recordings(NumRec).Epochs = length(Recordings(NumRec).StartAnalysis);

end

end