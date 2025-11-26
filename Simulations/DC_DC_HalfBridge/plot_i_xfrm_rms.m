%% plot_i_xfrm_rms
% Compute and plot the RMS value of the transformer current stored in
% Simulations/DC_DC_HalfBridge/i_xfrm_1.mat using a window of one switching
% period (T = 1 / 200 kHz).

scriptDir = fileparts(mfilename('fullpath'));
dataFile = fullfile(scriptDir, 'i_xfrm_1.mat');
switchingPeriod = 1 / 200e3; % seconds

if ~isfile(dataFile)
    error('Data file not found: %s', dataFile);
end

loaded = load(dataFile);
[timeVec, currentVec, signalLabel] = extractTimeSignal(loaded, dataFile);

% Ensure column vectors
timeVec = timeVec(:);
currentVec = currentVec(:);

% Sort and deduplicate the time base to avoid issues with interpolation.
[timeVec, sortIdx] = sort(timeVec);
currentVec = currentVec(sortIdx);
[timeVec, uniqueIdx] = unique(timeVec, 'stable');
currentVec = currentVec(uniqueIdx);
if numel(timeVec) < 2
    error('Time vector must contain at least two unique samples.');
end

% Compute RMS using an energy window that spans the last switching period.
currentSquared = currentVec .^ 2;
cumEnergy = cumtrapz(timeVec, currentSquared);
windowStartTimes = timeVec - switchingPeriod;
energyAtStart = interp1(timeVec, cumEnergy, windowStartTimes, 'linear', 'extrap');
windowEnergy = cumEnergy - energyAtStart;
hasFullWindow = windowStartTimes >= timeVec(1);
windowEnergy(~hasFullWindow) = NaN;
rmsValues = sqrt(windowEnergy / switchingPeriod);

% Plot original current and its RMS envelope.
figure('Name', 'Transformer Current RMS');
plot(timeVec, currentVec, 'Color', [0.4 0.4 0.4], 'DisplayName', sprintf('%s(t)', signalLabel));
hold on;
plot(timeVec, rmsValues, 'LineWidth', 1.8, 'Color', [0.85 0.33 0.1], ...
    'DisplayName', sprintf('RMS over %.2eus window', switchingPeriod * 1e6));
grid on;
xlabel('Time (s)');
ylabel('Current (A)');
title('Transformer Current and RMS Value (T = 1/200 kHz)');
legend('Location', 'best');

% Report a representative RMS figure using the last fully defined window.
validRMS = rmsValues(hasFullWindow);
if isempty(validRMS)
    warning('Not enough data points to cover a full switching period for RMS calculation.');
else
    fprintf('Last-window RMS of %s: %.4f A\n', signalLabel, validRMS(end));
end

%% Helper functions
function [timeVec, signalVec, label] = extractTimeSignal(dataStruct, sourceName)
    fields = fieldnames(dataStruct);
    for idx = 1:numel(fields)
        value = dataStruct.(fields{idx});
        if isnumeric(value) && ~isscalar(value)
            if size(value, 2) >= 2
                timeVec = value(:, 1);
                signalVec = value(:, 2);
                label = fields{idx};
                return;
            elseif size(value, 1) >= 2 && numel(fields) >= 2
                % Possible separate vectors stored in different fields.
                continue;
            end
        elseif isa(value, 'timeseries')
            timeVec = value.Time;
            signalVec = value.Data;
            label = value.Name;
            return;
        elseif isstruct(value) && all(isfield(value, {'time', 'signals'}))
            timeVec = value.time;
            if isfield(value.signals, 'values')
                signalVec = value.signals.values;
            elseif isnumeric(value.signals)
                signalVec = value.signals;
            else
                continue;
            end
            label = fields{idx};
            return;
        end
    end
    error('Could not infer a [time, signal] pair from %s.', sourceName);
end
