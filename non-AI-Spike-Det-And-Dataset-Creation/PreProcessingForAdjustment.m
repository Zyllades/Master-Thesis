function [Der, FiltData] = PreProcessingForAdjustment(RawData, DetectionParameters)

Fs = DetectionParameters.Fs;

% 1) Same filtering as detection
FiltData = Filter(RawData, DetectionParameters);
FiltData = FiltData(:);

% 2) Light smoothing BEFORE derivative
% This reduces high-frequency instability before differentiating
smoothWin = max(1, round(Fs*10/1000)); % 10 ms
FiltSmooth = movmean(FiltData, smoothWin);

% 3) First derivative estimate
LengthData = length(FiltSmooth);
Der = zeros(LengthData,1);

Der(1) = 0;
Der(2:end) = diff(FiltSmooth);

% 4) Tiny smoothing AFTER derivative
% Optional, keeps derivative sign more stable
derSmoothWin = max(1, round(Fs*5/1000)); % 5 ms
Der = movmean(Der, derSmoothWin);

end