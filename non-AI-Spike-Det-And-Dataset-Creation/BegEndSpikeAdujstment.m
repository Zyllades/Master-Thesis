function SecDetAdj = BegEndSpikeAdujstment(SecDet,Recording,DetectionParameters)
%{
Fs = DetectionParameters.Fs;

windowBegPlus  = round(Fs*30/1000);      % 0 ms originally
windowBegMinus = round(Fs*40/1000);    % 100 ms originally
BegEndLength   = round(Fs*100/1000);    % 125 ms originally
windowEndPlus  = round(Fs*30/1000);     % 50 ms originally
windowEndMinus = round(Fs*60/1000);     % 50 ms originally

SecDetAdj = struct();

for Derivation = 1:Recording.NumDerivation
    for k = 1:Recording.Epochs

        rawdata = GetData(Recording,k,Derivation,DetectionParameters);
        procdata = PreProcessing(rawdata, DetectionParameters);%zeid 
        n = length(rawdata);

        if isempty(SecDet(Derivation).Epoch(k).Det)
            SecDetAdj(Derivation).Epoch(k).Det = [];
        else
            for i = 1:size(SecDet(Derivation).Epoch(k).Det,1)

                BegSpike = round((SecDet(Derivation).Epoch(k).Det(i,1)/1000 - Recording.StartAnalysis(k)) * Fs);

                BegSpike = max(1, min(BegSpike, n));


                %zeid
                candidate = procdata(BegSpike:min(n, BegSpike + round(Fs*150/1000))); % here I use processed data to remove influence of slow waves since we use derivatives
                [~, posMax] = max(candidate);
                [~, posMin] = min(candidate);
                
                if posMin >= posMax
                    boundaryMode = "min"; % positive spike: bounded by pits
                    left = posMax;
                    right = posMin;
                else
                    boundaryMode = "max"; % negative spike: bounded by peaks
                    left = posMin;
                    right = posMax;
                end

                % approximate spike peak = derivative sign-switch point
                [~, relZero] = min(abs(candidate(left:right)));
                SpikePeak = BegSpike + left + relZero - 2;

                %end zeid


                %BegWinSbeg = max(1, BegSpike - windowBegMinus);
                %EndWinSbeg = min(n, BegSpike + windowBegPlus);
                BegWinSbeg = max(1, SpikePeak - round(Fs*70/1000));
                EndWinSbeg = max(1, SpikePeak - round(Fs*5/1000));


                if BegWinSbeg < EndWinSbeg
                    if boundaryMode == "min"  % zeid spike peak goes up
                        [~, pos] = min(rawdata(BegWinSbeg:EndWinSbeg)); %here we look for minimum before spike  onset as they are often defined by a sharp minimum
                        BegSpikeAdj = BegWinSbeg + pos - 1;
                    else % zeid spike peak goes down
                        [~, pos] = max(rawdata(BegWinSbeg:EndWinSbeg)); % search for maximum before spike onset
                        BegSpikeAdj = BegWinSbeg + pos - 1;
                    end
                else
                    BegSpikeAdj = BegSpike;
                end

                %BegWinSend = max(1, BegSpikeAdj + BegEndLength - windowEndMinus);
                %EndWinSend = min(n, BegSpikeAdj + BegEndLength + windowEndPlus);

                BegWinSend = max(1, SpikePeak + round(Fs*5/1000));
                EndWinSend = min(n, SpikePeak + round(Fs*70/1000));

                if BegWinSend < EndWinSend
                    if boundaryMode =="min" %zeid same as the beginning
                        [~, pos] = min(rawdata(BegWinSend:EndWinSend)); %same as above only it is search for spike end
                        EndSpikeAdj = BegWinSend + pos - 1;
                    else
                        [~, pos] = max(rawdata(BegWinSend:EndWinSend)); % search for maximum for spike end
                        EndSpikeAdj = BegWinSend + pos - 1;
                    end
                else
                    EndSpikeAdj = min(n, BegSpikeAdj + BegEndLength);
                end

                if EndSpikeAdj <= BegSpikeAdj
                    EndSpikeAdj = min(n, BegSpikeAdj + BegEndLength);
                end

                SecDetAdj(Derivation).Epoch(k).Det(i,1) = ...
                    (BegSpikeAdj/Fs + Recording.StartAnalysis(k)) * 1000;

                SecDetAdj(Derivation).Epoch(k).Det(i,2) = ...
                    (EndSpikeAdj/Fs + Recording.StartAnalysis(k)) * 1000;
            end
        end
    end
end
end
%}

% USE FOR DEBUG

 

Fs = DetectionParameters.Fs;

SecDetAdj = struct();

debugStart = 5.6; % seconds
debugEnd   = 6.1; % seconds

for Derivation = 1:Recording.NumDerivation
    for k = 1:Recording.Epochs

        rawdata = GetData(Recording,k,Derivation,DetectionParameters);
        [derAdj, filtdata] = PreProcessingForAdjustment(rawdata, DetectionParameters);
        n = length(rawdata);

        if isempty(SecDet(Derivation).Epoch(k).Det)
            SecDetAdj(Derivation).Epoch(k).Det = [];
        else
            for i = 1:size(SecDet(Derivation).Epoch(k).Det,1)

                detBeg_s = SecDet(Derivation).Epoch(k).Det(i,1) / 1000;
                detEnd_s = SecDet(Derivation).Epoch(k).Det(i,2) / 1000;

                %uncomment for debug
                %doDebug = (detEnd_s >= debugStart) && (detBeg_s <= debugEnd);
                doDebug = 0;

                BegSpike = round((detBeg_s - Recording.StartAnalysis(k)) * Fs);
                BegSpike = max(1, min(BegSpike, n));

                candidate = derAdj(BegSpike:min(n, BegSpike + round(Fs*150/1000)));
                
                % 1) Find strongest derivative point: this should belong to the sharp spike
                [~, posStrongDer] = max(abs(candidate));
                StrongDerSample = BegSpike + posStrongDer - 1;

                % optional compensation if your anchor is systematically late/early
                StrongDerSample = max(1, min(n, StrongDerSample));
                
                halfWindow = round(Fs*60/1000);
                
                BegSpikeAdj = max(1, StrongDerSample - halfWindow);
                EndSpikeAdj = min(n, StrongDerSample + halfWindow);
                
                SpikeAnchor = StrongDerSample;
                SecDetAdj(Derivation).Epoch(k).Det(i,1) = ...
                    (BegSpikeAdj/Fs + Recording.StartAnalysis(k)) * 1000;

                SecDetAdj(Derivation).Epoch(k).Det(i,2) = ...
                    (EndSpikeAdj/Fs + Recording.StartAnalysis(k)) * 1000;

                if doDebug
                    fprintf("\n================ DEBUG ================\n");
                    fprintf("D=%d | Epoch=%d | i=%d\n", Derivation, k, i);
                    fprintf("Original det: %.4f - %.4f s\n", detBeg_s, detEnd_s);
                
                    fprintf("StrongDer at %.4f s | der=%.4f | filt=%.4f\n", ...
                        StrongDerSample/Fs + Recording.StartAnalysis(k), ...
                        derAdj(StrongDerSample), filtdata(StrongDerSample));
                
                    fprintf("Adjusted det: %.4f - %.4f s\n", ...
                        SecDetAdj(Derivation).Epoch(k).Det(i,1)/1000, ...
                        SecDetAdj(Derivation).Epoch(k).Det(i,2)/1000);
                
                    fprintf("filt BegAdj=%.4f | filt Anchor=%.4f | filt EndAdj=%.4f\n", ...
                        filtdata(BegSpikeAdj), filtdata(SpikeAnchor), filtdata(EndSpikeAdj));
                
                    fprintf("=======================================\n");
                end
            end
        end
    end
end
end
