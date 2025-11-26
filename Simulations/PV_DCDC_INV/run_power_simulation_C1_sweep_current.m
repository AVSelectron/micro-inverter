% Sweep C1 values, run the Power_simulation_reverse model, and compare PV/INV results.
% For each C1 value the Simulink model is expected to generate pv.mat and inv.mat
% files containing numeric arrays with rows [t; p; i; v] (or transposed columns).
% The script reproduces the plots/stats from plot_pv_power_vs_voltage_last100ms.m
% and superimposes the data for every C2 case.

% ---- Configuration --------------------------------------------------------
C1_values = [7500e-6, 10000e-6, 15000e-6]; % Farads
modelFile = 'Power_simulation_reverse_CurrentControl.slx';
modelName = 'Power_simulation_reverse_CurrentControl';
windowVoltageSeconds = 0.01; % 10 ms window (p-v / i-v plots + stats)
windowTimeSeconds = 0.05;    % 50 ms window (time-domain plots)

datasets = { ...
    struct('file', 'pv.mat',  'name', 'PV',  ...
        'powerLabel', 'p_{PV}', 'currentLabel', 'i_{PV}', 'voltageLabel', 'v_{PV}'), ...
    struct('file', 'inv.mat', 'name', 'INV', ...
        'powerLabel', 'p_{INV}', 'currentLabel', 'i_{INV}', 'voltageLabel', 'v_{INV}') ...
};

% ---- Run simulations ------------------------------------------------------
load_system(modelFile);
caseTemplate = struct('C1', [], 'label', '', 'signals', [], 'windows', [], 'stats', []);
results = repmat(struct('dataset', [], 'cases', []), numel(datasets), 1);
for d = 1:numel(datasets)
    results(d).dataset = datasets{d};
    results(d).cases = repmat(caseTemplate, numel(C1_values), 1);
end

for idx = 1:numel(C1_values)
    C1_value = C1_values(idx);
    C1_uF = C1_value * 1e6;
    runLabel = sprintf('C1 = %.0f \\muF', C1_uF);

    fprintf('\nRunning simulation for %s...\n', runLabel);
    assignin('base', 'C1', C1_value);
    sim(modelName);

    for d = 1:numel(datasets)
        dataMatrix = loadDatasetMatrix(datasets{d}.file);
        signals = extractSignals(dataMatrix);
        windows = computeWindows(signals.t, windowVoltageSeconds, windowTimeSeconds);
        stats = computeStats(signals, windows);

        caseData = struct( ...
            'C1', C1_value, ...
            'label', runLabel, ...
            'signals', signals, ...
            'windows', windows, ...
            'stats', stats ...
        );

        results(d).cases(idx) = caseData;
        printStats(results(d).dataset, caseData);
    end
end

%bdclose(modelName);

% ---- Plotting -------------------------------------------------------------
for d = 1:numel(results)
    ds = results(d).dataset;
    cases = results(d).cases;
    plotVoltageFigure(ds, cases);
    plotTimeFigure(ds, cases);
    plotStatsFigure(ds, cases);
end

% ---- Helper functions -----------------------------------------------------
function dataMatrix = loadDatasetMatrix(matFile)
    loaded = load(matFile);
    fn = fieldnames(loaded);
    dataMatrix = [];
    for k = 1:numel(fn)
        candidate = loaded.(fn{k});
        if isnumeric(candidate) && ismatrix(candidate)
            if size(candidate, 1) >= 4
                transposed = candidate.';
                if size(transposed, 2) >= 4
                    dataMatrix = transposed;
                    return;
                end
            elseif size(candidate, 2) >= 4
                dataMatrix = candidate;
                return;
            end
        end
    end
    error('%s must contain a numeric array with columns [t, p, i, v].', matFile);
end

function signals = extractSignals(matrixData)
    signals = struct( ...
        't', matrixData(:, 1), ...
        'p', matrixData(:, 2), ...
        'i', matrixData(:, 3), ...
        'v', matrixData(:, 4));
end

function windows = computeWindows(t, windowVoltage, windowTime)
    tEnd = t(end);
    tStartVoltage = max(tEnd - windowVoltage, t(1));
    tStartTime = max(tEnd - windowTime, t(1));
    windows = struct( ...
        'windowVoltage', windowVoltage, ...
        'windowTime', windowTime, ...
        'tStartVoltage', tStartVoltage, ...
        'tStartTime', tStartTime, ...
        'tEnd', tEnd, ...
        'idxVoltage', t >= tStartVoltage & t <= tEnd, ...
        'idxTime', t >= tStartTime & t <= tEnd);
end

function stats = computeStats(signals, windows)
    vWin = signals.v(windows.idxVoltage);
    iWin = signals.i(windows.idxVoltage);
    pWin = signals.p(windows.idxVoltage);

    avg_v = mean(vWin);
    avg_i = mean(iWin);
    avg_p = mean(pWin);
    rms_i = sqrt(mean(iWin .^ 2));
    delta_v = max(vWin) - min(vWin);
    delta_i = max(iWin) - min(iWin);
    delta_p = max(pWin) - min(pWin);

    stats = struct( ...
        'avg_v', avg_v, ...
        'avg_i', avg_i, ...
        'avg_p', avg_p, ...
        'rms_i', rms_i, ...
        'delta_v', delta_v, ...
        'delta_i', delta_i, ...
        'delta_p', delta_p, ...
        'rms_i_rel', ratio(rms_i, avg_i), ...
        'delta_v_rel', ratio(delta_v, avg_v), ...
        'delta_i_rel', ratio(delta_i, avg_i), ...
        'delta_p_rel', ratio(delta_p, avg_p));
end

function r = ratio(val, ref)
    denom = max(abs(ref), eps);
    r = val ./ denom;
end

function printStats(ds, caseData)
    s = caseData.stats;
    w = caseData.windows;
    fprintf('%s dataset (%s, last 10 ms t \\in [%.6g, %.6g] s):\n', ...
        ds.name, caseData.label, w.tStartVoltage, w.tEnd);
    fprintf('  Avg %s = %.6g V | Avg %s = %.6g A | Avg %s = %.6g W\n', ...
        ds.voltageLabel, s.avg_v, ds.currentLabel, s.avg_i, ds.powerLabel, s.avg_p);
    fprintf('  RMS %s = %.6g A (%.3g × Avg %s)\n', ...
        ds.currentLabel, s.rms_i, s.rms_i_rel, ds.currentLabel);
    fprintf('  Delta %s = %.6g V (%.3g × Avg %s)\n', ...
        ds.voltageLabel, s.delta_v, s.delta_v_rel, ds.voltageLabel);
    fprintf('  Delta %s = %.6g A (%.3g × Avg %s)\n', ...
        ds.currentLabel, s.delta_i, s.delta_i_rel, ds.currentLabel);
    fprintf('  Delta %s = %.6g W (%.3g × Avg %s)\n', ...
        ds.powerLabel, s.delta_p, s.delta_p_rel, ds.powerLabel);
end

function plotVoltageFigure(ds, cases)
    styles = datasetPlotStyles(ds);
    figure('Name', sprintf('%s Power/Current vs Voltage', ds.name));
    yyaxis left;
    axLeft = gca;
    hold(axLeft, 'on');
    leftHandles = gobjects(numel(cases), 1);
    for idx = 1:numel(cases)
        c = cases(idx);
        curveColor = varyColor(styles.powerColor, idx, numel(cases));
        powerLineStyle = lineStyleForCapacitance(c.C1);
        leftHandles(idx) = plot(axLeft, ...
            c.signals.v(c.windows.idxVoltage), ...
            c.signals.p(c.windows.idxVoltage), ...
            'LineWidth', 1.5, ...
            'LineStyle', powerLineStyle, ...
            'Color', curveColor, ...
            'DisplayName', sprintf('%s (%s)', ds.powerLabel, c.label));
        if strcmpi(ds.name, 'PV')
            vData = c.signals.v(c.windows.idxVoltage);
            pData = c.signals.p(c.windows.idxVoltage);
            [vMin, minIdx] = min(vData);
            [vMax, maxIdx] = max(vData);
            plot(axLeft, vMin, pData(minIdx), 'v', 'MarkerSize', 6, ...
                'MarkerFaceColor', curveColor, 'MarkerEdgeColor', 'k', ...
                'HandleVisibility', 'off');
            text(axLeft, vMin, pData(minIdx), ...
                sprintf('%s v_{min}=%.1f V', c.label, vMin), ...
                'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
                'Color', curveColor, 'FontSize', 8, 'Interpreter', 'tex');
            plot(axLeft, vMax, pData(maxIdx), '^', 'MarkerSize', 6, ...
                'MarkerFaceColor', curveColor, 'MarkerEdgeColor', 'k', ...
                'HandleVisibility', 'off');
            text(axLeft, vMax, pData(maxIdx), ...
                sprintf('%s v_{max}=%.1f V', c.label, vMax), ...
                'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', ...
                'Color', curveColor, 'FontSize', 8, 'Interpreter', 'tex');
        end
    end
    ylabel(sprintf('%s (W)', ds.powerLabel));
    axLeft.YColor = styles.powerColor;

    yyaxis right;
    axRight = gca;
    hold(axRight, 'on');
    rightHandles = gobjects(numel(cases), 1);
    for idx = 1:numel(cases)
        c = cases(idx);
        curveColor = varyColor(styles.currentColor, idx, numel(cases));
        lineStyle = lineStyleForCapacitance(c.C1);
        rightHandles(idx) = plot(axRight, ...
            c.signals.v(c.windows.idxVoltage), ...
            c.signals.i(c.windows.idxVoltage), ...
            'LineWidth', 1.5, ...
            'LineStyle', lineStyle, ...
            'Color', curveColor, ...
            'DisplayName', sprintf('%s (%s)', ds.currentLabel, c.label));
        if strcmpi(ds.name, 'PV')
            vData = c.signals.v(c.windows.idxVoltage);
            iData = c.signals.i(c.windows.idxVoltage);
            [vMin, minIdx] = min(vData);
            [vMax, maxIdx] = max(vData);
            plot(axRight, vMin, iData(minIdx), 's', 'MarkerSize', 6, ...
                'MarkerFaceColor', curveColor, 'MarkerEdgeColor', 'k', ...
                'HandleVisibility', 'off');
            text(axRight, vMin, iData(minIdx), ...
                sprintf('%s v_{min}=%.1f V', c.label, vMin), ...
                'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
                'Color', curveColor, 'FontSize', 8, 'Interpreter', 'tex');
            plot(axRight, vMax, iData(maxIdx), 'd', 'MarkerSize', 6, ...
                'MarkerFaceColor', curveColor, 'MarkerEdgeColor', 'k', ...
                'HandleVisibility', 'off');
            text(axRight, vMax, iData(maxIdx), ...
                sprintf('%s v_{max}=%.1f V', c.label, vMax), ...
                'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', ...
                'Color', curveColor, 'FontSize', 8, 'Interpreter', 'tex');
        end
    end
    ylabel(sprintf('%s (A)', ds.currentLabel));
    axRight.YColor = styles.currentColor;

    grid on;
    xlabel(sprintf('%s (V)', ds.voltageLabel));
    legend([leftHandles; rightHandles], 'Location', 'best');
    title(sprintf(['%s Power and Current vs Voltage (last %.0f ms)'], ...
        ds.name, cases(1).windows.windowVoltage * 1e3));
end

function plotTimeFigure(ds, cases)
    figure('Name', sprintf('%s Signals vs Time', ds.name));
    titles = {sprintf('%s Power vs Time', ds.name), ...
              sprintf('%s Current vs Time', ds.name), ...
              sprintf('%s Voltage vs Time', ds.name)};
    ylabels = {sprintf('%s (W)', ds.powerLabel), ...
               sprintf('%s (A)', ds.currentLabel), ...
               sprintf('%s (V)', ds.voltageLabel)};
    signalsFields = {'p', 'i', 'v'};

    for row = 1:3
        subplot(3, 1, row);
        hold on;
        for idx = 1:numel(cases)
            c = cases(idx);
            plot(c.signals.t(c.windows.idxTime), ...
                c.signals.(signalsFields{row})(c.windows.idxTime), ...
                'LineWidth', 1.5, ...
                'LineStyle', lineStyleForCapacitance(c.C1), ...
                'DisplayName', c.label);
        end
        grid on;
        if row == 3
            xlabel('Time t (s)');
        end
        ylabel(ylabels{row});
        title(sprintf('%s (last %.0f ms)', titles{row}, ...
            cases(1).windows.windowTime * 1e3));
    end
    legend('Location', 'best');
end

function plotStatsFigure(ds, cases)
    figure('Name', sprintf('%s Stats vs C1', ds.name));
    t = tiledlayout(3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    C1_uF = [cases.C1] * 1e6;
    metrics = { ...
        struct('values', arrayfun(@(c) c.stats.avg_v, cases), ...
            'title', 'Average Voltage', 'ylabel', 'V'), ...
        struct('values', arrayfun(@(c) c.stats.avg_i, cases), ...
            'title', 'Average Current', 'ylabel', 'A'), ...
        struct('values', arrayfun(@(c) c.stats.avg_p, cases), ...
            'title', 'Average Power', 'ylabel', 'W'), ...
        struct('values', arrayfun(@(c) c.stats.rms_i_rel, cases), ...
            'title', 'RMS Current / Avg Current', 'ylabel', 'pu'), ...
        struct('values', arrayfun(@(c) c.stats.delta_v_rel, cases), ...
            'title', 'Delta Voltage / Avg Voltage', 'ylabel', 'pu'), ...
        struct('values', arrayfun(@(c) c.stats.delta_i_rel, cases), ...
            'title', 'Delta Current / Avg Current', 'ylabel', 'pu'), ...
        struct('values', arrayfun(@(c) c.stats.delta_p_rel, cases), ...
            'title', 'Delta Power / Avg Power', 'ylabel', 'pu') ...
    };

    for m = 1:numel(metrics)
        nexttile;
        values = metrics{m}.values;
        plot(C1_uF, values, '-o', 'LineWidth', 1.5);
        grid on;
        xlabel('C1 (\muF)');
        ylabel(metrics{m}.ylabel);
        title(metrics{m}.title);
        [yMinLimit, yMaxLimit] = paddedMetricLimits(values);
        ylim([yMinLimit, yMaxLimit]);
    end

    title(t, sprintf('%s Metrics vs C1 (last 10 ms window)', ds.name));
end

function [ymin, ymax] = paddedMetricLimits(values)
    values = values(:);
    vmin = min(values);
    vmax = max(values);
    if vmax == vmin
        base = max(abs(vmax), 1);
        pad = 0.1 * base;
        ymin = vmin - pad;
        ymax = vmax + pad;
        return;
    end
    ymin = vmin - 0.1 * max(abs(vmin), eps);
    ymax = vmax + 0.1 * max(abs(vmax), eps);
end

function styles = datasetPlotStyles(ds)
    % Default palette to ensure deterministic colors even for unknown datasets.
    styles.powerColor = [0 0.4470 0.7410];
    styles.currentColor = [0.8500 0.3250 0.0980];
    switch upper(ds.name)
        case 'PV'
            styles.powerColor = [0.0000 0.4470 0.7410];   % blue
            styles.currentColor = [0.2000 0.6000 0.2000]; % green
        case 'INV'
            styles.powerColor = [0.8500 0.3250 0.0980];   % orange
            styles.currentColor = [0.4660 0.6740 0.1880]; % green
    end
end

function color = varyColor(baseColor, idx, total)
    % Slightly lighten the base color for later traces to keep cases distinct.
    if total <= 1
        color = baseColor;
        return;
    end
    fraction = (idx - 1) / (total - 1);
    lightenFactor = 0.4 * fraction; % up to 40% lighter
    color = baseColor + (1 - baseColor) .* lightenFactor;
end

function style = lineStyleForCapacitance(C1_value)
    C1_uF = round(C1_value * 1e6);
    if abs(C1_uF - 15000) <= 1
        style = '-';   % 15,000 µF solid
    elseif abs(C1_uF - 10000) <= 1
        style = '--';  % 10,000 µF dashed
    elseif abs(C1_uF - 7500) <= 1
        style = ':';   % 7,500 µF dotted
    else
        style = '--';  % default fallback
    end
end
