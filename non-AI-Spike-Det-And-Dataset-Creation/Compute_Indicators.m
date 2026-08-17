function [SWI, SWIG, SWF] = Compute_Indicators(DetectedSpikes, Recording, DetectionParameters)

StartAnalysis = Recording.StartAnalysis;
EndAnalysis   = Recording.EndAnalysis;

Fs = DetectionParameters.Fs;
NumDer = Recording.NumDerivation;
NumElectrodes = length(Recording.ElectrodesDictionary.values);

GlobalSWI_line  = [];
GlobalSWIG_line = [];

SWF = 0;

for CurrentEpoch = 1:Recording.Epochs

    EpochDuration = EndAnalysis(CurrentEpoch) - StartAnalysis(CurrentEpoch);
    T_samples = round(EpochDuration * Fs);

    SpikeLine   = false(NumDer, T_samples);
    SpikeLineEl = false(NumElectrodes, T_samples);

    for Derivation = 1:NumDer

        Det = DetectedSpikes(Derivation).Epoch;

        posName = Recording.PositiveElectrodes(Derivation);
        negName = Recording.NegativeElectrodes(Derivation);
        
        if isKey(Recording.ElectrodesDictionary, posName)
            NumElLeft = Recording.ElectrodesDictionary(posName);
        else
            continue;
        end
        
        useNegative = false;
        if ~strcmp(negName, "AVG") && isKey(Recording.ElectrodesDictionary, negName)
            NumElRight = Recording.ElectrodesDictionary(negName);
            useNegative = true;
        end

        if length(Det) >= CurrentEpoch && ...
           isfield(Det(CurrentEpoch), 'Det') && ...
           size(Det(CurrentEpoch).Det, 1) > 2

            for IndexDetSpikes = 1:size(Det(CurrentEpoch).Det, 1)

                % DetectedSpikes are already in samples
                BegSk = round(Det(CurrentEpoch).Det(IndexDetSpikes, 1));
                EndSk = round(Det(CurrentEpoch).Det(IndexDetSpikes, 2));

                if BegSk > 0 && EndSk <= T_samples && EndSk > BegSk
                    SpikeLine(Derivation, BegSk:EndSk-1) = true;

                    SpikeLineEl(NumElLeft,  BegSk:EndSk-1) = true;
                    if useNegative
                        SpikeLineEl(NumElRight, BegSk:EndSk-1) = true;
                    end
                end
            end
        end
    end

    SumSpikeLine   = sum(SpikeLine, 1);
    SumSpikeLineEl = sum(SpikeLineEl, 1);

    [~, locsSpikes] = findpeaks(double(SumSpikeLine), ...
        'MINPEAKDISTANCE', ...
        round(DetectionParameters.MinimumDistance2Spikes/1000 * Fs));

    for index = 1:length(locsSpikes)
        localpeak = locsSpikes(index);
        MaxVal = SumSpikeLine(localpeak);
        Offset = 1;

        while localpeak + Offset <= length(SumSpikeLine) && ...
              SumSpikeLine(localpeak + Offset) == MaxVal
            Offset = Offset + 1;
        end

        locsSpikes(index) = localpeak + round(Offset/2);
    end

    index = 1;
    while index < length(locsSpikes)
        localpeak = locsSpikes(index);
        localpeakNext = locsSpikes(index+1);

        if localpeakNext - localpeak < ...
           round(DetectionParameters.MinimumDistance2Spikes/1000 * Fs)
            locsSpikes(index+1) = [];
        else
            index = index + 1;
        end
    end

    AtLeastOneSpikeInSecLine = zeros(1, EpochDuration);
    SpikeIn80PercInSecLineEl = zeros(1, EpochDuration);

    for NumSec = 1:EpochDuration
        idx1 = (NumSec-1)*Fs + 1;
        idx2 = NumSec*Fs;

        SpikeInThisSec   = SumSpikeLine(idx1:idx2);
        SpikeInThisSecEl = SumSpikeLineEl(idx1:idx2);

        if max(SpikeInThisSec) > 0
            AtLeastOneSpikeInSecLine(NumSec) = 1;
        end

        if max(SpikeInThisSecEl) >= 0.8 * NumElectrodes
            SpikeIn80PercInSecLineEl(NumSec) = 1;
        end
    end

    GlobalSWI_line  = [GlobalSWI_line AtLeastOneSpikeInSecLine];
    GlobalSWIG_line = [GlobalSWIG_line SpikeIn80PercInSecLineEl];

    if CurrentEpoch == 1 && Recording.AnalysisDuration >= 100
        index100 = 100 * Fs;
        ind = 0;

        while ind < length(locsSpikes) && locsSpikes(ind+1) <= index100
            ind = ind + 1;
        end

        SWF = ind;
    end
end

SWI  = mean(GlobalSWI_line) * 100;
SWIG = mean(GlobalSWIG_line) * 100;

end