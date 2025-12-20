function result = min_LCL_impedance(C_f, L_i, R_i, R_f, L_g, R_g, omega_bounds)
%MIN_LCL_IMPEDANCE Finds the minimum |Z_in(j·ω)| for an LCL filter.
%   RESULT = MIN_LCL_IMPEDANCE(C_f, L_i, R_i, R_f, L_g, R_g) evaluates the
%   converter-side input impedance Z_in(j·ω) and locates the minimum
%   magnitude with respect to ω for each provided C_f. Optional
%   OMEGA_BOUNDS controls the search interval:
%       [] (default)        : [w_res/50, 50·w_res] per capacitor value
%       [w_lo w_hi] vector  : same bounds for all capacitors
%       2xN matrix          : custom bounds per capacitor (columns map to C_f)
%
%   Returned fields:
%       omega_min       : ω giving the minimum magnitude
%       Z_min           : minimum |Z_in(j·ω_min)|
%       Z_min_complex   : complex impedance evaluated at ω_min

    if nargin < 7
        omega_bounds = [];
    end

    validateattributes(C_f, {'double'}, {'real', 'positive'});
    validateattributes(L_i, {'double'}, {'scalar', 'real', 'positive'});
    validateattributes(L_g, {'double'}, {'scalar', 'real', 'positive'});
    validateattributes(R_i, {'double'}, {'scalar', 'real'});
    validateattributes(R_f, {'double'}, {'real'});
    validateattributes(R_g, {'double'}, {'scalar', 'real'});

    orig_size = size(C_f);
    C_vec = C_f(:);
    if isscalar(R_f)
        R_vec = R_f * ones(size(C_vec));
    elseif numel(R_f) == numel(C_vec)
        R_vec = R_f(:);
    else
        error('min_LCL_impedance:BadRf', ...
            'R_f must be scalar or match the size of C_f.');
    end

    w_res = sqrt((L_i + L_g) ./ (L_i .* L_g .* C_vec));

    if isempty(omega_bounds)
        w_lo = max(w_res / 50, 1e-3);
        w_hi = w_res * 50;
    elseif numel(omega_bounds) == 2 && isvector(omega_bounds)
        w_lo = omega_bounds(1) * ones(size(C_vec));
        w_hi = omega_bounds(2) * ones(size(C_vec));
    elseif ismatrix(omega_bounds) && size(omega_bounds, 1) == 2 ...
            && size(omega_bounds, 2) == numel(C_vec)
        w_lo = omega_bounds(1, :).';
        w_hi = omega_bounds(2, :).';
    else
        error('min_LCL_impedance:BadBounds', ...
            'OMEGA_BOUNDS must be [], [wlo whi], or 2xN matching C_f.');
    end

    omega_min = zeros(size(C_vec));
    Z_min = zeros(size(C_vec));
    Z_min_complex = zeros(size(C_vec));

    for idx = 1:numel(C_vec)
        wl = w_lo(idx);
        wh = w_hi(idx);
        if wl <= 0 || ~(wh > wl)
            error('min_LCL_impedance:InvalidBounds', ...
                'Bounds must satisfy 0 < w_lo < w_hi.');
        end
        obj = @(w) impedance_mag_sq(w, C_vec(idx), R_vec(idx), ...
            L_i, R_i, L_g, R_g);
        [w_opt, mag_sq_min] = fminbnd(obj, wl, wh);
        omega_min(idx) = w_opt;
        Z_min(idx) = sqrt(max(mag_sq_min, 0));
        Z_min_complex(idx) = compute_impedance(w_opt, C_vec(idx), R_vec(idx), ...
            L_i, R_i, L_g, R_g);
    end

    result.omega_min = reshape(omega_min, orig_size);
    result.Z_min = reshape(Z_min, orig_size);
    result.Z_min_complex = reshape(Z_min_complex, orig_size);
end

function val = impedance_mag_sq(omega, C_f, R_f, L_i, R_i, L_g, R_g)
    Zin = compute_impedance(omega, C_f, R_f, L_i, R_i, L_g, R_g);
    val = abs(Zin).^2;
end

function Zin = compute_impedance(omega, C_f, R_f, L_i, R_i, L_g, R_g)
    Z_Li = R_i + 1i .* omega .* L_i;
    Z_Cf = R_f + 1 ./ (1i .* omega .* C_f);
    Z_Lg = R_g + 1i .* omega .* L_g;
    Z_sh = 1 ./ (1 ./ Z_Cf + 1 ./ Z_Lg);
    Zin = Z_Li + Z_sh;
end
