function result = LCL_input_impedance(omega, L_i, R_i, C_f, R_f, L_g, R_g)
%LCL_INPUT_IMPEDANCE Input impedance of an LCL filter seen from L_i.
%   RESULT = LCL_INPUT_IMPEDANCE(OMEGA, L_i, R_i, C_f, R_f, L_g, R_g)
%   evaluates the complex impedance looking into the converter-side
%   inductor L_i. The network model is:
%       - L_i with series resistance R_i
%       - Shunt branch formed by C_f with ESR R_f
%       - Grid-side inductor L_g with series resistance R_g to ground
%   OMEGA can be a scalar or vector of angular frequencies [rad/s].
%
%   The returned struct contains:
%       Z_in          : complex impedance vs. OMEGA
%       w_res         : natural resonance frequency at the provided C_f
%       xi            : damping coefficient at (C_f, R_f)
%       w_res_fun     : @(C_f) resonance frequency handle
%       xi_fun        : @(C_f, R_f) damping coefficient handle
%
%   All calculations use element-wise operations so scalars or arrays of
%   matching dimensions can be provided for the passive components.
    if nargin < 7 || isempty(R_g)
        R_g = 0;
    end
    if nargin < 6
        error('LCL_input_impedance:NotEnoughInputs', ...
            'Inputs must include omega, L_i, R_i, C_f, R_f, L_g.');
    end
    if nargin < 5 || isempty(R_f)
        R_f = 0;
    end
    if nargin < 3 || isempty(R_i)
        R_i = 0;
    end

    validateattributes(omega, {'double'}, {'vector', 'real'}, mfilename, 'omega');
    validateattributes(L_i, {'double'}, {'real', 'positive'}, mfilename, 'L_i');
    validateattributes(C_f, {'double'}, {'real', 'positive'}, mfilename, 'C_f');
    validateattributes(L_g, {'double'}, {'real', 'positive'}, mfilename, 'L_g');
    validateattributes(R_i, {'double'}, {'real'}, mfilename, 'R_i');
    validateattributes(R_f, {'double'}, {'real'}, mfilename, 'R_f');
    validateattributes(R_g, {'double'}, {'real'}, mfilename, 'R_g');

    omega = omega(:); % ensure column vector for consistent broadcasting

    % Component impedances
    Z_Li = R_i + 1i .* omega .* L_i;
    Z_Cf = R_f + 1 ./ (1i .* omega .* C_f);
    Z_Lg = R_g + 1i .* omega .* L_g;

    % Parallel branch: C_f in series with R_f shunting L_g with R_g
    Z_shunt = 1 ./ (1 ./ Z_Cf + 1 ./ Z_Lg);
    Z_in = Z_Li + Z_shunt;

    % Resonance and damping expressions
    sum_L = L_i + L_g;
    L_eq = (L_i .* L_g) ./ sum_L;                % L_i || L_g
    loss_offset = (R_i ./ L_i) + (R_g ./ L_g) - (R_i + R_g) ./ sum_L;
    w_res_fun = @(C_val) sqrt(sum_L ./ (L_i .* L_g .* C_val));
    xi_fun = @(C_val, R_val) 0.5 .* sqrt((L_i .* L_g .* C_val) ./ sum_L) .* ...
        (R_val .* (1 ./ L_i + 1 ./ L_g) + loss_offset);

    result.Z_in = Z_in;
    result.w_res = w_res_fun(C_f);
    result.xi = xi_fun(C_f, R_f);
    result.w_res_fun = w_res_fun;
    result.xi_fun = xi_fun;
end
