function plot_i_xfrm_rms_csv
% plot_i_xfrm_rms_csv
% Compute and plot the RMS value of the transformer currents stored in
% Simulations/DC_DC_HalfBridge/i_xfrm_1.csv and i_xfrm_2.csv using a window
% of one switching period (T = 1 / 200 kHz).

switchingPeriod = 1 / 200e3; % seconds
scriptDir = fileparts(mfilename('fullpath'));
csvFiles = {fullfile(scriptDir, 'i_xfrm_1.csv'), ...
            fullfile(scriptDir, 'i_xfrm_2.csv')};
resistances = [0.012, 0.26]; % Ohms for i_xfrm_1 and i_xfrm_2 respectively

figure('Name', 'Transformer Current RMS (CSV)');
hold on;
plotStyles = lines(numel(csvFiles));

for idx = 1:numel(csvFiles)
    dataFile = csvFiles{idx};
    if ~isfile(dataFile)
        warning('Data file not found: %s. Skipping.', dataFile);
        continue;
    end

    [timeVec, currentVec, signalLabel] = loadCsvSignal(dataFile);

    currentSquared = currentVec .^ 2;
    cumEnergy = cumtrapz(timeVec, currentSquared);
    windowStartTimes = timeVec - switchingPeriod;
    energyAtStart = interp1(timeVec, cumEnergy, windowStartTimes, 'linear', 'extrap');
    windowEnergy = cumEnergy - energyAtStart;
    hasFullWindow = windowStartTimes >= timeVec(1);
    windowEnergy(~hasFullWindow) = NaN;
    rmsValues = sqrt(windowEnergy / switchingPeriod);

    styleColor = plotStyles(idx, :);
    plot(timeVec, currentVec, 'Color', styleColor, 'LineWidth', 1, ...
        'DisplayName', sprintf('%s(t)', signalLabel));
    plot(timeVec, rmsValues, 'LineWidth', 1.8, 'Color', styleColor, ...
        'LineStyle', '--', ...
        'DisplayName', sprintf('%s RMS (%.2eus window)', signalLabel, switchingPeriod * 1e6));

    validRMS = rmsValues(hasFullWindow);
    if isempty(validRMS)
        warning('Not enough data in %s to cover a full switching period.', dataFile);
    else
        lastRms = validRMS(end);
        power = lastRms ^ 2 * resistances(idx);
        fprintf('%s: Last-window RMS = %.4f A | Power (R = %.3f Ω) = %.4f W\n', ...
            signalLabel, lastRms, resistances(idx), power);
    end
end

grid on;
xlabel('Time (s)');
ylabel('Current (A)');
title('Transformer Currents and RMS Values from CSV (T = 1/200 kHz)');
legend('Location', 'best');

end

function [timeVec, currentVec, signalLabel] = loadCsvSignal(dataFile)
    opts = detectImportOptions(dataFile, 'VariableNamingRule', 'preserve');
    opts = setvartype(opts, 'double');
    tbl = readtable(dataFile, opts);

    timeVec = tbl{:, 1};
    currentVec = tbl{:, 2};
    signalLabel = opts.VariableNames{2};

    [timeVec, sortIdx] = sort(timeVec(:));
    currentVec = currentVec(sortIdx);
    [timeVec, uniqueIdx] = unique(timeVec, 'stable');
    currentVec = currentVec(uniqueIdx);

    if numel(timeVec) < 2
        error('Time vector from %s must contain at least two unique samples.', dataFile);
    end
end
