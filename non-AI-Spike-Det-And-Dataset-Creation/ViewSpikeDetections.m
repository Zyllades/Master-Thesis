function T = ViewSpikeDetections(spikeFile, derivation)

S = load(spikeFile);
SpikeDB = S.SpikeDB;

% If no derivation is given, list all derivations
if nargin < 2
    for d = 1:length(SpikeDB.DetPerDerivation)
        det = SpikeDB.DetPerDerivation{d};

        fprintf("\nDerivation %d: %s - %s | %d detections\n", ...
            d, ...
            SpikeDB.PositiveElectrodes(d), ...
            SpikeDB.NegativeElectrodes(d), ...
            size(det,1));

        if isempty(det)
            fprintf("No detections\n");
        else
            disp(det(1:min(10,end),:) / 1000)
        end
    end

    T = [];
    return;
end

% If derivation is given, show full timing table
det = SpikeDB.DetPerDerivation{derivation};

fprintf("\nDerivation %d: %s - %s | %d detections\n", ...
    derivation, ...
    SpikeDB.PositiveElectrodes(derivation), ...
    SpikeDB.NegativeElectrodes(derivation), ...
    size(det,1));

if isempty(det)
    fprintf("No detections\n");
    T = [];
else
    times = SpikeDB.StartTime + seconds(det(:,1)/1000);

    T = table(times, det(:,1)/1000, det(:,2)/1000, ...
        'VariableNames', {'ClockTime','Start_s','End_s'});

    disp(T);
end

end