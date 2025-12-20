function [invL_total, L_total, Lf, Lg, Cf] = root_invL_solver(varargin)
%ROOT_INVL_SOLVER Solve the inverse-inductance cubic from root_invL.m.
%
%   [invL_total, L_total, Lf, Lg, Cf] = ROOT_INVL_SOLVER('RBase', 1.613, ...
%       'FSwitch', 10e3, 'TDDTarget', 5, 'Ratio', 0.75, ...
%       'Tol', 1e-12, 'MaxIter', 50)
%
%   Required name/value arguments:
%       'RBase'      - Base impedance in ohms (> 0).
%       'TDDTarget'  - Target TDD (%) for the grid-side current (> 0).
%       Either 'FSwitch' (Hz) or 'OmegaSwitch' (rad/s) must be provided.
%
%   Optional name/value arguments:
%       'Ratio'   - Inductance ratio r = Lf / (Lf + Lg), default 0.75.
%       'Tol'     - Relative tolerance for the Newton solver, default 1e-12.
%       'MaxIter' - Maximum Newton iterations, default 50.
%
%   Outputs:
%       invL_total - Inverse of the total inductance (1 / L) in H^-1.
%       L_total    - Total inductance L in henries.
%       Lf         - Inverter-side inductance in henries.
%       Lg         - Grid-side inductance in henries.
%       Cf         - Filter capacitance derived from Z_LCL = L / Cf in farads.
%
%   When called without output arguments the function prints the results.
%
%   This solver mirrors the behaviour of the Python implementation found in
%   Calculations/root_invL_solver.py.

% Parse and validate inputs ------------------------------------------------
p = inputParser;
p.FunctionName = 'root_invL_solver';

addParameter(p, 'RBase', [], @(x) validateattributes(x, {'numeric'}, ...
    {'scalar', 'real', 'positive'}));
addParameter(p, 'FSwitch', [], @(x) validateattributes(x, {'numeric'}, ...
    {'scalar', 'real', 'positive'}));
addParameter(p, 'OmegaSwitch', [], @(x) validateattributes(x, {'numeric'}, ...
    {'scalar', 'real', 'positive'}));
addParameter(p, 'TDDTarget', [], @(x) validateattributes(x, {'numeric'}, ...
    {'scalar', 'real', 'positive'}));
addParameter(p, 'Ratio', 0.75, @(x) validateattributes(x, {'numeric'}, ...
    {'scalar', 'real', '>', 0, '<', 1}));
addParameter(p, 'Tol', 1e-12, @(x) validateattributes(x, {'numeric'}, ...
    {'scalar', 'real', 'positive'}));
addParameter(p, 'MaxIter', 50, @(x) validateattributes(x, {'numeric'}, ...
    {'scalar', 'real', 'positive'}));

parse(p, varargin{:});
opts = p.Results;

if isempty(opts.RBase) || isempty(opts.TDDTarget)
    error('root_invL_solver:MissingRequired', ...
        'RBase and TDDTarget must be provided.');
end

if isempty(opts.FSwitch) && isempty(opts.OmegaSwitch)
    error('root_invL_solver:MissingFrequency', ...
        'Specify either ''FSwitch'' (Hz) or ''OmegaSwitch'' (rad/s).');
end

if ~isempty(opts.FSwitch) && ~isempty(opts.OmegaSwitch)
    error('root_invL_solver:ConflictingFrequency', ...
        'Provide only one of ''FSwitch'' or ''OmegaSwitch''.');
end

if opts.MaxIter ~= floor(opts.MaxIter)
    error('root_invL_solver:InvalidIter', ...
        'MaxIter must be an integer value.');
end

% Derived quantities -------------------------------------------------------
if ~isempty(opts.OmegaSwitch)
    omega = opts.OmegaSwitch;
else
    omega = 2 * pi * opts.FSwitch;
end

rBase = opts.RBase;
tddTarget = opts.TDDTarget;
ratio = opts.Ratio;

bCoeff = omega * tddTarget / (50 * rBase);
cCoeff = ratio * (1 - ratio) * tddTarget * omega^3 / (50 * rBase^3);

if bCoeff <= 0 || cCoeff <= 0
    error('root_invL_solver:InvalidCoefficients', ...
        'Computed cubic coefficients must be positive.');
end

% Newton-Raphson iteration -------------------------------------------------
invL = sqrt(cCoeff / bCoeff); % dominant balance initial guess
converged = false;

for iter = 1:opts.MaxIter
    value = cubic_value(invL, bCoeff, cCoeff);
    derivative = cubic_derivative(invL, bCoeff);

    if derivative == 0
        error('root_invL_solver:ZeroDerivative', ...
            'Zero derivative encountered during iteration.');
    end

    nextInvL = invL - value / derivative;

    if abs(nextInvL - invL) <= opts.Tol * max(1.0, abs(nextInvL))
        invL = nextInvL;
        converged = true;
        break;
    end

    invL = nextInvL;
end

if ~converged
    error('root_invL_solver:NoConvergence', ...
        'Newton iteration did not converge within %d steps.', opts.MaxIter);
end

if invL <= 0
    error('root_invL_solver:NonPositiveRoot', ...
        'Computed inverse inductance must be positive.');
end

invL_total = invL;
L_total = 1 / invL_total;
Lf = ratio * L_total;
Lg = (1 - ratio) * L_total;
Cf = L_total / (rBase^2);

% Verbose output when no return arguments ----------------------------------
if nargout == 0
    fprintf('Inverse total inductance (1/L): %.6f H^-1\n', invL_total);
    fprintf('Total inductance (L): %.9f H\n', L_total);
    fprintf('Inverter-side inductance (Lf): %.9f H\n', Lf);
    fprintf('Grid-side inductance (Lg): %.9f H\n', Lg);
    fprintf('Filter capacitance (Cf): %.9e F\n', Cf);
end

end

% Local helper functions ---------------------------------------------------
function value = cubic_value(invL, bCoeff, cCoeff)
value = invL^3 + bCoeff * invL^2 - cCoeff;
end

function deriv = cubic_derivative(invL, bCoeff)
deriv = 3 * invL^2 + 2 * bCoeff * invL;
end
