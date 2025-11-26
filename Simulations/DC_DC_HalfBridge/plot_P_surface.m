% Surface plot of P(d1, Ls) using parameters from Basics.m
vpv = 33;      % PV panel voltage
n_values = [7, 6, 5]; % Transformer turns ratios to visualize
d2 = 0.2825;   % Duty cycle Q2 (not used in equation, kept for completeness)
fsw = 200e3;   % Switching frequency
Vout = 400;    % DC output voltage

% Sweep ranges
d1 = linspace(0, 1, 200);
% Lower limit chosen so that |P| reaches ~350 W near d2 ≈ 0 (d1 ≈ 1) -> Ls on the order of tens of nH
Ls = logspace(log10(10e-9), log10(100e-6), 200);

[D1, LsGrid] = meshgrid(d1, Ls);
colors = lines(numel(n_values));

figure;
hold on;
surf(D1, LsGrid, 250*ones(size(D1)), 'FaceAlpha', 0.25, 'EdgeColor', 'none', 'FaceColor', [0.9 0.2 0.2]);
surf_handles = gobjects(size(n_values));
for idx = 1:numel(n_values)
    n = n_values(idx);
    P = (1./(fsw .* LsGrid)) .* vpv .* (1 - D1).^2 .* (vpv - D1 .* Vout ./ n);
    surf_handles(idx) = surf(D1, LsGrid, P, 'EdgeColor', 'none', 'FaceColor', colors(idx,:), 'FaceAlpha', 0.65);
end
xlabel('d1');
ylabel('L_s (H)');
zlabel('P');
title('P(d1, L_s) for n = 7, 6, 5');
set(gca, 'YScale', 'log');
caxis([0 350]);
zlim([0 350]);
colorbar;
grid on;
legend(surf_handles, arrayfun(@(nv) sprintf('n = %d', nv), n_values, 'UniformOutput', false), 'Location', 'northeast');
view(135, 30);

% Alternative surface using d1 = 1 - d2, sweeping d2 in [0, 1]
d2_sweep = linspace(0, 1, 200);
[D2, LsGrid2] = meshgrid(d2_sweep, Ls);

figure;
hold on;
surf(D2, LsGrid2, 250*ones(size(D2)), 'FaceAlpha', 0.25, 'EdgeColor', 'none', 'FaceColor', [0.9 0.2 0.2]);
surf_handles2 = gobjects(size(n_values));
for idx = 1:numel(n_values)
    n = n_values(idx);
    D1_alt = 1 - D2;
    P_d2 = (1./(fsw .* LsGrid2)) .* vpv .* (1 - D1_alt).^2 .* (vpv - D1_alt .* Vout ./ n);
    surf_handles2(idx) = surf(D2, LsGrid2, P_d2, 'EdgeColor', 'none', 'FaceColor', colors(idx,:), 'FaceAlpha', 0.65);
end
xlabel('d2');
ylabel('L_s (H)');
zlabel('P');
title('P(d2, L_s) using d1 = 1 - d2 for n = 7, 6, 5');
set(gca, 'YScale', 'log');
caxis([0 350]);
zlim([0 350]);
colorbar;
grid on;
legend(surf_handles2, arrayfun(@(nv) sprintf('n = %d', nv), n_values, 'UniformOutput', false), 'Location', 'northeast');
view(135, 30);
