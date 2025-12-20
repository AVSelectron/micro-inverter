function wave = plot_dual_node_voltages(params)
%PLOT_DUAL_NODE_VOLTAGES Visualize v_1(t), v_2(t) with capacitor dynamics.
%   This helper wraps DUAL_NODE_POWER_MODEL assuming:
%       1) DC PV current Ipv is constant (set from Pi and V2), with no ac
%          injection (Ipv~ = 0).
%       2) Instantaneous power pi(t) = Pi - Pi_tilde * cos(2*w*t + Fhii),
%          and Ii(t) = pi(t) / v2(t) is solved implicitly by the ODE.
%       3) Parasitic shunt capacitors C1 (primary) and C2 (secondary) are
%          tied directly across v1 and v2, affecting the dynamics via
%          C1*dv1/dt and C2*dv2/dt.
%       4) Turns ratio n dictates v1(t) = v2(t) / n.
%
%   WAVE = PLOT_DUAL_NODE_VOLTAGES(PARAMS) returns the computed waveforms and
%   produces a figure with v1(t) and v2(t).
%
%   Required PARAMS fields:
%       Pi        : average power component [W]
%       Pi_tilde  : cosine amplitude of pi(t) [W]
%       w         : base pulsation in pi(t) (rad/s)
%       V2        : average secondary voltage [V]
%       n         : turns ratio (I1/I2 = n)
%       C1, C2    : shunt capacitances on primary/secondary nodes [F]
%
%   Optional fields:
%       Fhii        : phase shift of cosine term [rad] (default 0)
%       numPeriods  : number of cosine periods to plot (default 2)
%       numSamples  : number of time points (default 2000)
%
%   Example:
%       params = struct('Pi', 400, 'Pi_tilde', 80, 'w', 2*pi*50, ...
%           'V2', 230, 'n', 3, 'C1', 5e-6, 'C2', 8e-6, ...
%           'Fhii', 0, 'numPeriods', 2);
%       wave = plot_dual_node_voltages(params);
%       % wave now contains v1(t), v2(t), and the solved ripple currents.
%
arguments
    params struct
end

required = {'Pi','Pi_tilde','w','V2','n','C1','C2'};
for k = 1:numel(required)
    fld = required{k};
    if ~isfield(params, fld)
        error('plot_dual_node_voltages:MissingField', ...
            'params.%s must be provided.', fld);
    end
end

defaults = struct('Fhii', 0, 'numPeriods', 2, 'numSamples', 2000);
fields = fieldnames(defaults);
for k = 1:numel(fields)
    fld = fields{k};
    if ~isfield(params, fld) || isempty(params.(fld))
        params.(fld) = defaults.(fld);
    end
end

validateattributes(params.Pi, {'double'}, {'scalar', 'finite'}, mfilename, 'Pi');
validateattributes(params.Pi_tilde, {'double'}, {'scalar', 'finite'}, mfilename, 'Pi_tilde');
validateattributes(params.w, {'double'}, {'scalar', 'nonnegative'}, mfilename, 'w');
validateattributes(params.V2, {'double'}, {'scalar', 'finite', 'positive'}, mfilename, 'V2');
validateattributes(params.n, {'double'}, {'scalar', 'finite', 'positive'}, mfilename, 'n');
validateattributes(params.C1, {'double'}, {'scalar', 'finite', 'nonnegative'}, mfilename, 'C1');
validateattributes(params.C2, {'double'}, {'scalar', 'finite', 'nonnegative'}, mfilename, 'C2');
validateattributes(params.Fhii, {'double'}, {'scalar', 'finite'}, mfilename, 'Fhii');
validateattributes(params.numPeriods, {'double'}, {'scalar', 'finite', 'positive'}, mfilename, 'numPeriods');
validateattributes(params.numSamples, {'double'}, {'scalar', 'finite', 'positive'}, mfilename, 'numSamples');

if params.numSamples < 100
    error('plot_dual_node_voltages:Resolution', ...
        'numSamples should be at least 100 for a meaningful plot.');
end

if abs(params.Pi_tilde) > params.Pi
    error('plot_dual_node_voltages:PowerBounds', ...
        '|Pi_tilde| must be <= Pi to keep pi(t) non-negative with constant Ii.');
end

if params.w > 0
    period = pi / params.w; % period of cos(2*w*t)
else
    period = 1; % arbitrary when pi(t) is constant
end

numSamples = params.numSamples;
t = linspace(0, params.numPeriods * period, numSamples).';

V1_avg_target = params.V2 / params.n;
Ipv_guess = params.Pi / V1_avg_target;

meanError = @(Ipv_val) mean(run_simulation(Ipv_val).v2) - params.V2;

% Find a bracket for the root.
scale_low = 0.1;
scale_high = 10;
Ipv_low = max(scale_low * Ipv_guess, 1e-6);
Ipv_high = scale_high * Ipv_guess;
err_low = meanError(Ipv_low);
err_high = meanError(Ipv_high);
bracket_iters = 0;
while err_low * err_high > 0 && bracket_iters < 5
    scale_low = scale_low / 2;
    scale_high = scale_high * 2;
    Ipv_low = max(scale_low * Ipv_guess, 1e-6);
    Ipv_high = scale_high * Ipv_guess;
    err_low = meanError(Ipv_low);
    err_high = meanError(Ipv_high);
    bracket_iters = bracket_iters + 1;
end

if err_low * err_high > 0
    warning('plot_dual_node_voltages:NoIpvSolution', ...
        'Unable to enforce <v2>=V2; using initial guess for Ipv.');
    Ipv_const = Ipv_guess;
else
    Ipv_const = fzero(meanError, [Ipv_low, Ipv_high], optimset('Display','off'));
end

wave = run_simulation(Ipv_const);
wave.Ipv_const = Ipv_const;
wave.V1_avg = mean(wave.v1);
wave.V2_avg = mean(wave.v2);

figure;
plot(wave.t, wave.v1, 'LineWidth', 1.5); hold on;
plot(wave.t, wave.v2, 'LineWidth', 1.5);
hold off;
legend({'v_1(t)','v_2(t)'}, 'Location','best');
xlabel('Time [s]');
ylabel('Voltage [V]');
title('Node voltages derived from prescribed power waveform');
grid on;

fprintf('Average V1 = %.3f V, Average V2 = %.3f V\n', wave.V1_avg, wave.V2_avg);
fprintf('Constant Ipv = %.3f A (no ac injection)\n', wave.Ipv_const);

    function sim = run_simulation(Ipv_value)
        model = struct();
        model.n = params.n;
        model.C1 = params.C1;
        model.C2 = params.C2;
        model.v2_0 = params.V2;
        model.Pi = params.Pi;
        model.Pi_tilde = params.Pi_tilde;
        model.w = params.w;
        model.Fhii = params.Fhii;
        model.Ipv = Ipv_value * ones(numSamples, 1);
        model.Ipvtilde = zeros(numSamples, 1);
        sim = dual_node_power_model(t, model);
    end
end
