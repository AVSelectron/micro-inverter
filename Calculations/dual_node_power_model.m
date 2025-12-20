function result = dual_node_power_model(t, model)
%DUAL_NODE_POWER_MODEL Solve the two-node circuit described in the prompt.
%   RESULT = DUAL_NODE_POWER_MODEL(T, MODEL) evaluates the voltages on the
%   primary (v1) and secondary (v2) nodes plus the currents through every
%   branch using the relations:
%       - Current sources I1, I1~ mirror I2, I2~ through the turns ratio n
%       - Instantaneous power pi(t) = v2(t) * (Ii + Ii~) with
%         pi(t) = Pi - Pi_tilde * cos(2*w*t + Fhii)
%       - Ideal transformer behaviour: v1 = v2 / n and Ixf_p = -n*Ixf_s
%       - KCL on each node including the capacitors C1 and C2
%   The time vector T must be monotonically increasing.
%
%   MODEL fields:
%       n           : current ratio (I1/I2 = I1~/I2~ = n)     [unitless]
%       C1, C2      : capacitances on primary/secondary node [F]
%       Pi          : average component of pi(t)            [W]
%       Pi_tilde    : cosine amplitude of pi(t)             [W]
%       w           : fundamental frequency (rad/s)
%       Fhii        : phase shift (rad) for cosine
%       Ipv, Ipvtilde: primary current sources              [A]
%
%   All waveform inputs must be vectors with the same length as T.

t = t(:);
if isempty(t)
    error('dual_node_power_model:EmptyTime', 'Time vector must be non-empty.');
end
if ~isstruct(model)
    error('dual_node_power_model:ModelStruct', 'Second argument must be a struct.');
end

required = {'n','C1','C2','Pi','Pi_tilde','w'};
for k = 1:numel(required)
    fld = required{k};
    if ~isfield(model, fld)
        error('dual_node_power_model:MissingField', 'model.%s is required.', fld);
    end
end

defaults = struct('v2_0', 0, 'Fhii', 0);
fields = fieldnames(defaults);
for k = 1:numel(fields)
    fld = fields{k};
    if ~isfield(model, fld) || isempty(model.(fld))
        model.(fld) = defaults.(fld);
    end
end

validateattributes(model.n, {'double'}, {'scalar','finite','positive'}, mfilename, 'model.n');
validateattributes(model.C1, {'double'}, {'scalar','finite','positive'}, mfilename, 'model.C1');
validateattributes(model.C2, {'double'}, {'scalar','finite','positive'}, mfilename, 'model.C2');
validateattributes(model.Pi, {'double'}, {'scalar','finite'}, mfilename, 'model.Pi');
validateattributes(model.Pi_tilde, {'double'}, {'scalar','finite'}, mfilename, 'model.Pi_tilde');
validateattributes(model.w, {'double'}, {'scalar','finite','nonnegative'}, mfilename, 'model.w');
validateattributes(model.Fhii, {'double'}, {'scalar','finite'}, mfilename, 'model.Fhii');

if ~isfield(model, 'Ipv')
    model.Ipv = [];
end
if ~isfield(model, 'Ipvtilde')
    model.Ipvtilde = [];
end

N = numel(t);
dt = diff(t);
if any(dt <= 0)
    error('dual_node_power_model:TimeNotIncreasing', ...
        'Time vector must be strictly increasing.');
end

signals.Ipv = expandSignal(model.Ipv, N);
signals.Ipvtilde = expandSignal(model.Ipvtilde, N);

pi_fun = @(tau) model.Pi - model.Pi_tilde .* cos(2 .* model.w .* tau + model.Fhii);
Ipv_data = signals.Ipv + signals.Ipvtilde;
Ipv_fun = @(tau) interp1(t, Ipv_data, tau, 'linear', 'extrap');

denom = model.C2 + model.C1 / (model.n.^2);
v_eps = 1e-6;

ode_rhs = @(tau, v) nodeDerivativeContinuous(tau, v, pi_fun, Ipv_fun, denom, v_eps, model.n);
opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);
warningsState = warning('off','MATLAB:ode15s:IntegrationTolNotMet');
try
    [t_sol, v2] = ode15s(ode_rhs, t, model.v2_0, opts);
catch solverErr
    warning(warningsState);
    error('dual_node_power_model:IntegrationFailed', ...
        'Stiff solver failed: %s', solverErr.message);
end
warning(warningsState);
v2 = v2(:);
t_sol = t_sol(:);
t = t_sol(1:numel(v2));

if numel(v2) < N
    warning('dual_node_power_model:EarlyTermination', ...
        'Integration stopped early at t = %.3g s.', t_sol(end));
    signals.Ipv = signals.Ipv(1:numel(v2));
    signals.Ipvtilde = signals.Ipvtilde(1:numel(v2));
end

pi_vals = pi_fun(t);
v_eff = enforceVoltage(v2, pi_vals, v_eps);
Ii_total = pi_vals ./ v_eff;
dv2 = arrayfun(@(tau, v) ode_rhs(tau, v), t, v2);

v1 = v2 ./ model.n;
Ipv_total = signals.Ipv + signals.Ipvtilde;

Ixf_primary = -(Ipv_total + (model.C1 / model.n) .* dv2);
Ixf_secondary = -Ixf_primary ./ model.n;
Ic1 = (model.C1 / model.n) .* dv2;
Ic2 = model.C2 .* dv2;

result.t = t;
result.v1 = v1;
result.v2 = v2;
result.Ii_total = Ii_total;
result.pi = pi_vals;
result.currents.primary.Ipv = signals.Ipv;
result.currents.primary.Ipvtilde = signals.Ipvtilde;
result.currents.primary.Ixf = Ixf_primary;
result.currents.primary.Ic1 = Ic1;
result.currents.secondary.Ixf = Ixf_secondary;
result.currents.secondary.Ic2 = Ic2;
result.metadata.n = model.n;
result.metadata.C1 = model.C1;
result.metadata.C2 = model.C2;
result.metadata.Pi = model.Pi;
result.metadata.Pi_tilde = model.Pi_tilde;
result.metadata.w = model.w;
result.metadata.Fhii = model.Fhii;
end

function dvdt = nodeDerivativeContinuous(tau, v, pi_fun, Ipv_fun, denom, v_eps, n)
    pi_val = pi_fun(tau);
    v_eff = enforceVoltage(v, pi_val, v_eps);
    Ii = pi_val ./ v_eff;
    Ipv_tot = Ipv_fun(tau);
    dvdt = -(Ii + Ipv_tot ./ n) ./ denom;
end

function v_eff = enforceVoltage(v, pi_val, v_eps)
    v_eff = v;
    mask = abs(v_eff) < v_eps;
    if any(mask)
        signs = sign(pi_val(mask));
        signs(signs == 0) = 1;
        v_eff(mask) = v_eps .* signs;
    end
end

function sig = expandSignal(data, N)
    if isempty(data)
        sig = zeros(N, 1);
    else
        data = data(:);
        validateattributes(data, {'double'}, {'vector', 'numel', N}, ...
            mfilename, 'signal');
        sig = data;
    end
end
