function plot_i_xfrm_rms_csv
% plot_i_xfrm_rms_csv
% Compute and plot the RMS value of the transformer currents stored in
% Simulations/DC_DC_HalfBridge/i_xfrm_1.csv and i_xfrm_2.csv using a window
% of one switching period (T = 1 / 200 kHz). Also compute the windowed
% average and RMS for the sky currents stored in i_sky_1.csv and i_sky_2.csv.

switchingPeriod = 1 / 200e3; % seconds
scriptDir = fileparts(mfilename('fullpath'));
csvFiles = {fullfile(scriptDir, 'i_xfrm_1.csv'), ...
            fullfile(scriptDir, 'i_xfrm_2.csv')};
resistances = [0.012, 0.26]; % Ohms for i_xfrm_1 and i_xfrm_2 respectively
skyCurrents = {fullfile(scriptDir, 'i_sky_1.csv'), ...
               fullfile(scriptDir, 'i_sky_2.csv')};
qCurrents = {fullfile(scriptDir, 'i_Q_1.csv'), ...
             fullfile(scriptDir, 'i_Q_2.csv')};

figure('Name', 'Transformer Current RMS (CSV)');
hold on;
plotStyles = lines(numel(csvFiles));
maxTimeXfrm = -inf;

for idx = 1:numel(csvFiles)
    dataFile = csvFiles{idx};
    if ~isfile(dataFile)
        warning('Data file not found: %s. Skipping.', dataFile);
        continue;
    end

    [timeVec, currentVec, signalLabel] = loadCsvSignal(dataFile);

    [rmsValues, ~, hasFullWindow] = computeWindowStats(timeVec, currentVec, switchingPeriod);

    if ~isempty(timeVec)
        maxTimeXfrm = max(maxTimeXfrm, timeVec(end));
    end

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
if isfinite(maxTimeXfrm)
    xlim([max(0, maxTimeXfrm - 4 * switchingPeriod), maxTimeXfrm]);
end

figure('Name', 'Q Current RMS (CSV)');
hold on;
plotStyles = lines(numel(qCurrents));
maxTimeQ = -inf;

for idx = 1:numel(qCurrents)
    dataFile = qCurrents{idx};
    if ~isfile(dataFile)
        warning('Data file not found: %s. Skipping.', dataFile);
        continue;
    end

    [timeVec, currentVec, signalLabel] = loadCsvSignal(dataFile);

    % Discard samples with |current| > 20 A (also excluded from RMS)
    validMask = abs(currentVec) <= 20;
    timeVec = timeVec(validMask);
    currentVec = currentVec(validMask);

    if numel(timeVec) < 2
        warning('Insufficient valid data in %s after filtering |I|>20A. Skipping.', dataFile);
        continue;
    end

    [rmsValues, ~, hasFullWindow] = computeWindowStats(timeVec, currentVec, switchingPeriod);

    if ~isempty(timeVec)
        maxTimeQ = max(maxTimeQ, timeVec(end));
    end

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
        fprintf('%s: Last-window RMS = %.4f A\n', signalLabel, validRMS(end));
    end
end

grid on;
xlabel('Time (s)');
ylabel('Current (A)');
title('Q Currents and RMS Values from CSV (T = 1/200 kHz)');
legend('Location', 'best');
if isfinite(maxTimeQ)
    xlim([max(0, maxTimeQ - 4 * switchingPeriod), maxTimeQ]);
end
ylim([-2 15]);

figure('Name', 'Sky Current Average and RMS (CSV)');
hold on;
plotStyles = lines(numel(skyCurrents));
maxTimeSky = -inf;

for idx = 1:numel(skyCurrents)
    dataFile = skyCurrents{idx};
    if ~isfile(dataFile)
        warning('Data file not found: %s. Skipping.', dataFile);
        continue;
    end

    [timeVec, currentVec, signalLabel] = loadCsvSignal(dataFile);

    [rmsValues, meanValues, hasFullWindow] = computeWindowStats(timeVec, currentVec, switchingPeriod);

    if ~isempty(timeVec)
        maxTimeSky = max(maxTimeSky, timeVec(end));
    end

    styleColor = plotStyles(idx, :);
    plot(timeVec, currentVec, 'Color', styleColor, 'LineWidth', 1, ...
        'DisplayName', sprintf('%s(t)', signalLabel));
    plot(timeVec, rmsValues, 'LineWidth', 1.8, 'Color', styleColor, ...
        'LineStyle', '--', ...
        'DisplayName', sprintf('%s RMS (%.2eus window)', signalLabel, switchingPeriod * 1e6));
    plot(timeVec, meanValues, 'LineWidth', 1.3, 'Color', styleColor, ...
        'LineStyle', ':', ...
        'DisplayName', sprintf('%s Avg (%.2eus window)', signalLabel, switchingPeriod * 1e6));

    validRMS = rmsValues(hasFullWindow);
    validMean = meanValues(hasFullWindow);
    if isempty(validRMS) || isempty(validMean)
        warning('Not enough data in %s to cover a full switching period.', dataFile);
    else
        fprintf('%s: Last-window RMS = %.4f A | Avg = %.4f A\n', ...
            signalLabel, validRMS(end), validMean(end));
    end
end

grid on;
xlabel('Time (s)');
ylabel('Current (A)');
title('Sky Currents: Average and RMS Values from CSV (T = 1/200 kHz)');
legend('Location', 'best');
if isfinite(maxTimeSky)
    xlim([max(0, maxTimeSky - 4 * switchingPeriod), maxTimeSky]);
end

end

function [rmsValues, meanValues, hasFullWindow] = computeWindowStats(timeVec, signalVec, windowLength)
    windowStartTimes = timeVec - windowLength;
    hasFullWindow = windowStartTimes >= timeVec(1);

    cumSignal = cumtrapz(timeVec, signalVec);
    signalAtStart = interp1(timeVec, cumSignal, windowStartTimes, 'linear', 'extrap');
    windowSignal = cumSignal - signalAtStart;
    windowSignal(~hasFullWindow) = NaN;
    meanValues = windowSignal / windowLength;

    cumEnergy = cumtrapz(timeVec, signalVec .^ 2);
    energyAtStart = interp1(timeVec, cumEnergy, windowStartTimes, 'linear', 'extrap');
    windowEnergy = cumEnergy - energyAtStart;
    windowEnergy(~hasFullWindow) = NaN;
    rmsValues = sqrt(windowEnergy / windowLength);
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
