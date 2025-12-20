% plot_LCL_resonance.m
% Sweep resonance frequency and damping ratio vs. C_f and R_f.

Li = 590e-6;    % H
Lg = 200e-6;    % H
Ri = 80e-3;     %#ok<NASGU>
Rg = 30e-3;     %#ok<NASGU>

Cf_vals = logspace(log10(50e-9), log10(1e-6), 200);
Rf_vals = linspace(0, 5, 200);

Leq = (Li * Lg) / (Li + Lg);
w_res_vals = sqrt((Li + Lg) ./ (Li * Lg .* Cf_vals));

[Cf_grid, Rf_grid] = meshgrid(Cf_vals, Rf_vals);
xi_grid = 0.5 .* Rf_grid .* sqrt(Cf_grid ./ Leq);

figure;
semilogx(Cf_vals * 1e9, w_res_vals / (2*pi*1e3), 'LineWidth', 1.5);
xlabel('C_f [nF]');
ylabel('f_{res} [kHz]');
grid on;
title('LCL Resonance Frequency vs. C_f');

figure;
surf(Cf_grid * 1e9, Rf_grid, xi_grid, 'EdgeColor', 'none');
view(135, 30);
xlabel('C_f [nF]');
ylabel('R_f [\Omega]');
zlabel('\xi');
title('LCL Damping Ratio \xi(C_f, R_f)');
colorbar;
set(gca, 'XScale', 'log');
