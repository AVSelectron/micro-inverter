% Plot power/current vs voltage (last 10 ms) and time-domain signals (last 50 ms)
% for both PV and inverter datasets. Relies on .mat files containing numeric
% arrays with rows [t; p; i; v] (or transposed columns).

datasets = { ...
    struct('file', 'pv.mat',  'name', 'PV',  ...
        'powerLabel', 'p_{PV}', 'currentLabel', 'i_{PV}', 'voltageLabel', 'v_{PV}'), ...
    struct('file', 'inv.mat', 'name', 'INV', ...
        'powerLabel', 'p_{INV}', 'currentLabel', 'i_{INV}', 'voltageLabel', 'v_{INV}') ...
};

for k = 1:numel(datasets)
    processDataset(datasets{k});
end

function processDataset(ds)
    dataStruct = load(ds.file);
    fieldNames = fieldnames(dataStruct);
    dataMatrix = [];

    for n = 1:numel(fieldNames)
        candidate = dataStruct.(fieldNames{n});
        if isnumeric(candidate) && ismatrix(candidate)
            if size(candidate, 1) >= 4
                transposed = candidate.';
                if size(transposed, 2) >= 4
                    dataMatrix = transposed;
                    break;
                end
            elseif size(candidate, 2) >= 4
                dataMatrix = candidate;
                break;
            end
        end
    end

    if isempty(dataMatrix)
        error('%s must contain at least one numeric 2-D array with columns [t, p, i, v].', ds.file);
    end

    t = dataMatrix(:, 1);
    p = dataMatrix(:, 2);
    i = dataMatrix(:, 3);
    v = dataMatrix(:, 4);

    windowVoltageSeconds = 0.01; % 10 ms for voltage plots/stats
    windowTimeSeconds = 0.05;    % 50 ms for time-domain plots

    tEnd = t(end);
    tStartVoltage = max(tEnd - windowVoltageSeconds, t(1));
    tStartTime = max(tEnd - windowTimeSeconds, t(1));

    idxVoltage = t >= tStartVoltage & t <= tEnd;
    idxTime = t >= tStartTime & t <= tEnd;

    % Metrics over last 10 ms window.
    v_window = v(idxVoltage);
    i_window = i(idxVoltage);
    p_window = p(idxVoltage);

    avg_v = mean(v_window);
    avg_i = mean(i_window);
    avg_p = mean(p_window);

    rms_i = sqrt(mean(i_window .^ 2));

    delta_v = max(v_window) - min(v_window);
    delta_i = max(i_window) - min(i_window);
    delta_p = max(p_window) - min(p_window);

    fprintf('\n%s dataset (last 10 ms, t in [%.6g, %.6g] s):\n', ...
        ds.name, tStartVoltage, tEnd);
    fprintf('  Average %s = %.6g V\n', ds.voltageLabel, avg_v);
    fprintf('  Average %s = %.6g A\n', ds.currentLabel, avg_i);
    fprintf('  Average %s = %.6g W\n', ds.powerLabel, avg_p);
    fprintf('  RMS %s = %.6g A\n', ds.currentLabel, rms_i);
    fprintf('  Delta %s = %.6g V\n', ds.voltageLabel, delta_v);
    fprintf('  Delta %s = %.6g A\n', ds.currentLabel, delta_i);
    fprintf('  Delta %s = %.6g W\n', ds.powerLabel, delta_p);

    figure('Name', sprintf('%s Power/Current vs Voltage', ds.name));
    yyaxis left;
    plot(v(idxVoltage), p(idxVoltage), 'LineWidth', 1.5);
    ylabel(sprintf('%s (W)', ds.powerLabel));

    yyaxis right;
    plot(v(idxVoltage), i(idxVoltage), 'LineWidth', 1.5);
    ylabel(sprintf('%s (A)', ds.currentLabel));

    grid on;
    xlabel(sprintf('%s (V)', ds.voltageLabel));
    legend(ds.powerLabel, ds.currentLabel, 'Location', 'best');
    title(sprintf(['%s Power and Current vs Voltage (last %.0f ms, ' ...
        't \\in [%.6g, %.6g] s)'], ds.name, windowVoltageSeconds * 1e3, ...
        tStartVoltage, tEnd));

    figure('Name', sprintf('%s Signals vs Time', ds.name));
    subplot(3, 1, 1);
    plot(t(idxTime), p(idxTime), 'LineWidth', 1.5);
    grid on;
    ylabel(sprintf('%s (W)', ds.powerLabel));
    title(sprintf('%s Power vs Time (last %.0f ms, t \\in [%.6g, %.6g] s)', ...
        ds.name, windowTimeSeconds * 1e3, tStartTime, tEnd));

    subplot(3, 1, 2);
    plot(t(idxTime), i(idxTime), 'LineWidth', 1.5);
    grid on;
    ylabel(sprintf('%s (A)', ds.currentLabel));
    title(sprintf('%s Current vs Time (last %.0f ms, t \\in [%.6g, %.6g] s)', ...
        ds.name, windowTimeSeconds * 1e3, tStartTime, tEnd));

    subplot(3, 1, 3);
    plot(t(idxTime), v(idxTime), 'LineWidth', 1.5);
    grid on;
    xlabel('Time t (s)');
    ylabel(sprintf('%s (V)', ds.voltageLabel));
    title(sprintf('%s Voltage vs Time (last %.0f ms, t \\in [%.6g, %.6g] s)', ...
        ds.name, windowTimeSeconds * 1e3, tStartTime, tEnd));
end
