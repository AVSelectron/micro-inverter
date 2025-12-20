% SeriesNetworkImpedance.m
% Draws the Llt-Lfb-Lf1-Cfb-Lf1-Lfb-Llt series network and computes its impedance.

% Load component parasitics
Parasitics;
if exist('L_g','var')
    L_g = double(L_g);
else
    L_g = 0;
end
if exist('r_g','var')
    R_g = double(r_g);
else
    R_g = 0;
end
if exist('Zac','var')
    Zac = double(Zac);
else
    Zac = inf;
end
if exist('fac','var')
    f_ac = double(fac);
else
    f_ac = 0;
end
if f_ac > 0
    f_start = f_ac / 2;
else
    f_start = 100;
end
f_start = max(f_start, eps);

% Build frequency sweep
f = logspace(log10(f_start), 9, 2000); % fac/2 to 1 GHz
omega = 2*pi*f;

% Total impedance for nominal l_lt1
Z_total = seriesNetworkImpedance(omega, l_lt1, L_fb, r_fb, c_fb, ...
    L_f1, r_Lf1, c_Lf1, C_fb, r_cfb, l_cfb, C_f, r_cf, l_cf, L_g, r_g, Zac, f_ac);

% Plot schematic representation
figure;
axis equal;
axis off;
hold on;
x = linspace(0, 6, 7);
plot([0 6], [0 0], 'k', 'LineWidth', 1.5);
component_labels = {'L_{lt}','L_{fb}','L_{f1}','C_{fb} || C_{f} || (L_{g}+R_{g}+Z_{ac})','L_{f1}','L_{fb}','L_{lt}'};
for k = 1:numel(component_labels)
    text(x(k), 0.1, component_labels{k}, 'HorizontalAlignment','center');
    plot([x(k) x(k)], [0.05 -0.05], 'k', 'LineWidth', 1.5);
end
title('Series network: L_{lt} + L_{fb} + L_{f1} + C_{fb} + L_{f1} + L_{fb} + L_{lt}');

% Plot impedance magnitude and phase
figure;
subplot(2,1,1);
semilogx(f, abs(Z_total), 'LineWidth', 1.5);
xlabel('Frequency [Hz]');
ylabel('|Z| [\Omega]');
grid on;
ylim([0 2000]);
title('Total impedance magnitude');

subplot(2,1,2);
semilogx(f, rad2deg(angle(Z_total)), 'LineWidth', 1.5);
xlabel('Frequency [Hz]');
ylabel('\angle Z [deg]');
grid on;
title('Total impedance phase');

% Show complex impedance expression at nominal frequency
f_nom = 100e3;
omega_nom = 2*pi*f_nom;
Z_total_nom = Z_total(find(f>=f_nom,1));
fprintf('Z_total(%.0f kHz) = %.3f %+.3fj Ohms\n', f_nom/1e3, real(Z_total_nom), imag(Z_total_nom));

% Sweep l_lt between 10 nH and 100 nH
l_lt_vals = linspace(10e-9, 100e-9, 5);
figure;
hold on;
colors = lines(numel(l_lt_vals));
for idx = 1:numel(l_lt_vals)
    Z_total_val = seriesNetworkImpedance(omega, l_lt_vals(idx), L_fb, r_fb, c_fb, ...
        L_f1, r_Lf1, c_Lf1, C_fb, r_cfb, l_cfb, C_f, r_cf, l_cf, L_g, r_g, Zac, f_ac);
    semilogx(f, abs(Z_total_val), 'LineWidth', 1.2, 'Color', colors(idx,:));
end
hold off;
xlabel('Frequency [Hz]');
ylabel('|Z| [\Omega]');
grid on;
legend(arrayfun(@(val) sprintf('l_{lt} = %.0f nH', val*1e9), l_lt_vals, 'UniformOutput', false), ...
    'Location', 'best');
ylim([0 2000]);
title('|Z(f)| for l_{lt} sweep');

% Surface plot of |Z(f, l_{lt})|
f_surf = logspace(7, 9, 400); % 10 MHz to 1 GHz
omega_surf = 2*pi*f_surf;
l_lt_surf = linspace(10e-9, 100e-9, 50);
Z_mag = zeros(numel(f_surf), numel(l_lt_surf));
for idx = 1:numel(l_lt_surf)
    Z_mag(:, idx) = abs(seriesNetworkImpedance(omega_surf, l_lt_surf(idx), L_fb, r_fb, c_fb, ...
        L_f1, r_Lf1, c_Lf1, C_fb, r_cfb, l_cfb, C_f, r_cf, l_cf, L_g, r_g, Zac, f_ac));
end
[F_grid, Llt_grid] = meshgrid(f_surf, l_lt_surf);
figure;
surf(F_grid, Llt_grid * 1e9, Z_mag.', 'EdgeColor', 'none');
set(gca, 'XScale', 'log');
xlabel('Frequency [Hz]');
ylabel('l_{lt} [nH]');
zlabel('|Z| [\Omega]');
title('|Z(f, l_{lt})| surface');
colorbar;
zlim([0 2000]);

function Z_total = seriesNetworkImpedance(omega, l_lt, L_fb, r_fb, c_fb, ...
    L_f1, r_Lf1, c_Lf1, C_fb, R_cfb, L_cfb, C_f, R_cf, L_cf, L_g, R_g, Zac, f_threshold)
    if nargin < 18 || isempty(f_threshold)
        f_threshold = 0;
    end
    Z_Llt = 1i .* omega .* l_lt;
    Z_Lfb = Z_ferriteBead(omega, L_fb, r_fb, c_fb);
    Z_Lf1 = Z_powerInductor(omega, L_f1, r_Lf1, c_Lf1);
    Z_Cfb = Z_bypassCap(omega, C_fb, R_cfb, L_cfb);
    Z_Cf  = Z_bypassCap(omega, C_f, R_cf, L_cf);
    Zac_vec = Zac * ones(size(omega));
    if f_threshold > 0
        hf_mask = omega > 2*pi*f_threshold;
        Zac_vec(hf_mask) = 0;
    end
    Z_gridBranch = R_g + 1i .* omega .* L_g + Zac_vec;
    Z_caps = 1 ./ (1./Z_Cfb + 1./Z_Cf + 1./Z_gridBranch);
    Z_total = Z_Llt + Z_Lfb + Z_Lf1 + Z_caps + Z_Lf1 + Z_Lfb + Z_Llt;
end

function Z = Z_ferriteBead(omega, L, R, C)
    %Add Rs
    Y = 1./R + 1./(1i*omega*L) + 1i*omega*C;
    Z = 1./Y;
    %Z = 1./Y + Rs;
end

function Z = Z_powerInductor(omega, L, R, C)
    %Z_series = R + 1i*omega*L;
    %Add Rp
    %Y = 1./Rp + 1./(1i*omega*L) + 1i*omega*C;
    Y = 1./(1i*omega*L) + 1i*omega*C;
    Z = 1./Y + R;
end

function Z = Z_bypassCap(omega, C, R, L)
    Z = R + 1i*omega*L + 1./(1i*omega*C);
end
