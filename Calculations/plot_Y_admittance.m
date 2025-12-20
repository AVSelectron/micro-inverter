% plot_Y_admittance.m
% Plots |Y_admittance| versus Cf for fixed L, r, and switching frequency.

L = 790e-6;                   % Henries
r = 0.75;                     % ratio
wsw = 2*pi*100e3;             % rad/s
S=450;
Vg=230;
Rbase=Vg^2/S;
Li = r * L;
Lg = L - Li;
Leq = (Lg .* Li) ./ (Lg + Li);

Cf = logspace(log10(50e-9), log10(1e-6), 1000);  % filter capacitance sweep [F]
Cf_nF = Cf * 1e9;
Cf_ref = 57e-9;
Y = abs(Y_admittance(Cf, L, wsw, r));
Y_ref = abs(Y_admittance(Cf_ref, L, wsw, r));
Y_norm = Y / Y_ref;
TDD=50*Rbase.*Y;
wres = 1 ./ sqrt(Leq .* Cf);
fres_khz = wres / (2*pi*1e3);
ZLCL_pu=sqrt(L./Cf)./Rbase;

leftColor = [0 0.4470 0.7410];
rightColor = [0.8500 0.3250 0.0980];
impColor = [0.3010 0.7450 0.9330];
admColor = [0.9290 0.6940 0.1250];

figure;
tiledlayout(2,1,'TileSpacing','compact');
ax1 = nexttile;
yyaxis(ax1,'left');
ax1.YAxis(1).Color = leftColor;
hTDD = semilogx(ax1, Cf_nF, TDD, 'LineWidth', 1.5, 'Color', leftColor);
hold(ax1, 'on');
hTDD5 = yline(ax1, 5, '--', 'LineWidth', 1, 'Color', leftColor, 'DisplayName', 'TDD = 5%');
ylabel(ax1, 'TDD [%]');
title(ax1, 'TDD% for L=790 \muH, r=0.75, f_{sw}=100 kHz');
grid(ax1, 'on');
yyaxis(ax1,'right');
ax1.YAxis(2).Color = rightColor;
hFres = semilogx(ax1, Cf_nF, fres_khz, '-', 'LineWidth', 1.2, 'Color', rightColor);
hold(ax1, 'on');
hF50 = yline(ax1, 50, 'Color', rightColor, 'LineStyle', '--', 'LineWidth', 1, 'DisplayName', 'f_{res} = 50 kHz');
vCf = xline(ax1, 57e-9 * 1e9, 'Color', [0.4940 0.1840 0.5560], 'LineStyle', '--', 'LineWidth', 1, 'DisplayName', 'C_f = 57 nF');
ylabel(ax1, 'f_{res} [kHz]');
legend(ax1, [hTDD, hTDD5, hFres, hF50, vCf], {'TDD','TDD = 5%','f_{res}','f_{res} = 50 kHz','C_f = 57 nF'}, 'Location', 'best');

ax2 = nexttile;
yyaxis(ax2, 'left');
ax2.YAxis(1).Color = impColor;
hZ = semilogx(ax2, Cf_nF, ZLCL_pu, 'LineWidth', 1.5, 'Color', impColor);
ylabel(ax2, 'Z_{LCL} [p.u.]');
hold(ax2, 'on');
yyaxis(ax2, 'right');
ax2.YAxis(2).Color = admColor;
hY = semilogx(ax2, Cf_nF, Y_norm, '-', 'LineWidth', 1.2, 'Color', admColor);
ylabel(ax2, '|Y(j\omega_{sw})| / |Y(C_f = 57 nF)|');
xRef = xline(ax2, Cf_ref * 1e9, 'Color', [0.6350 0.0780 0.1840], 'LineStyle', '--', 'LineWidth', 1, 'DisplayName', 'C_f = 57 nF');
xlabel(ax2, 'C_f [nF]');
title(ax2, 'Z_{LCL,pu} and |Y| versus C_f');
grid(ax2, 'on');
legend(ax2, [hZ, hY, xRef], {'Z_{LCL,pu}','|Y| / |Y_{57 nF}|','C_f = 57 nF'}, 'Location', 'best');
linkaxes([ax1, ax2], 'x');
