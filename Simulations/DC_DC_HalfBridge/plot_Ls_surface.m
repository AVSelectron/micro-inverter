% Plot Ls surface vs vpv and LR_pu for n = 5, 6, and 7
% Ranges: vpv = [24 58] V, LR_pu = [0.01 0.1]

clear; clc;

P = 250;            % Power in watts
fsw = 200e3;        % Switching frequency in Hz
Vout = 400;         % Output voltage in volts
n_values = [5, 6, 7];  % Transformer turns ratios to evaluate
LR_plot = [0.02, 0.05, 0.1]; % Specific LR_pu values for 2D plot
n_plot = [6, 7];              % Turns ratios for 2D plot

% Parameters for LR(vpv) at fixed Ls
Ls_targets = [0.15e-6, 0.3e-6, 0.6e-6]; % Target Ls values in henry
n_LR_line = 6;                             % Turns ratio for LR(vpv) plot

vpv_vec = linspace(24, 58, 60);
LR_vec = linspace(0.01, 0.1, 60);
[VPV, LR] = meshgrid(vpv_vec, LR_vec);

for idx = 1:numel(n_values)
    n = n_values(idx);
    % Equation from Simulations/DC_DC_HalfBridge/Basics.m (line 28)
    Ls = (VPV.^2 .* (1 - n .* VPV ./ Vout .* (1 - LR)).^2 .* LR) ./ (P .* fsw);
    Ls_uH = Ls * 1e6; % convert to microhenry

    figure;
    surf(VPV, LR, Ls_uH, 'EdgeColor', 'none');
    view(135, 30);
    xlabel('v_{pv} (V)');
    ylabel('L_R (pu)');
    zlabel('L_s (\muH)');
    title(sprintf('L_s Surface (n = %d)', n));
    colorbar;
end

% 2D plot of Ls(vpv) for n = 6 and n = 7 at selected LR_pu values
figure;
hold on;
line_styles = {'-', '--', '-.'};
for n_line_idx = 1:numel(n_plot)
    n_line = n_plot(n_line_idx);
    for lr = LR_plot
        Ls_line = (vpv_vec.^2 .* (1 - n_line .* vpv_vec ./ Vout .* (1 - lr)).^2 .* lr) ./ (P .* fsw);
        style = line_styles{mod(n_line_idx - 1, numel(line_styles)) + 1};
        plot(vpv_vec, Ls_line * 1e6, style, 'DisplayName', sprintf('n = %d, L_R = %.2f pu', n_line, lr));
    end
end
hold off;
grid on;
xlabel('v_{pv} (V)');
ylabel('L_s (\muH)');
title('L_s vs v_{pv} for n = 6 and n = 7');
legend('Location', 'best');

% 2D plot of LR_pu(vpv) for fixed Ls values and n = 6
figure;
hold on;
colors = lines(numel(Ls_targets));
for idx_ls = 1:numel(Ls_targets)
    Ls_target = Ls_targets(idx_ls);
    LR_solution = nan(size(vpv_vec));
    for i = 1:numel(vpv_vec)
        vpv_val = vpv_vec(i);
        k = n_LR_line * vpv_val / Vout;
        b = 1 - k;
        A = Ls_target * P * fsw / vpv_val^2;
        coeffs = [k^2, 2 * b * k, b^2, -A];
        r = roots(coeffs);
        r_real = r(abs(imag(r)) < 1e-9 & real(r) > 0);
        if ~isempty(r_real)
            % pick the smallest positive real solution
            LR_solution(i) = min(real(r_real));
        end
    end
    plot(vpv_vec, LR_solution, 'Color', colors(idx_ls, :), 'LineWidth', 1.5, ...
        'DisplayName', sprintf('L_s = %.2f \\muH', Ls_target * 1e6));
end
hold off;
grid on;
xlabel('v_{pv} (V)');
ylabel('L_R (pu)');
title(sprintf('L_R vs v_{pv} for n = %d', n_LR_line));
legend('Location', 'best');
