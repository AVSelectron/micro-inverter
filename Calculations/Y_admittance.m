function Y = Y_admittance(Cf, L, wsw, r)
%Y_ADMITTANCE Admittance magnitude for the LCL network at omega = wsw.
%   Implements |Y(j*wsw)| for the LCL branch shown in Calculations/y.png:
%       Y = (1/(r*(1-r)*L^2*Cf)) / (wsw * (wsw^2 - 1/(r*(1-r)*L*Cf)))
%   Inputs may be scalars or arrays; operations are element-wise.

    k = r .* (1 - r);                             % coupling factor term
    numerator = 1 ./ (k .* (L.^2) .* Cf);
    resonance_shift = wsw.^2 - 1 ./ (k .* L .* Cf);
    Y = numerator ./ (wsw .* resonance_shift);
end
