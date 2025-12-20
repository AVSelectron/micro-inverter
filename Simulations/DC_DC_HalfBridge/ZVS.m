% Symbolic system for vc1(s) and time-domain inverse
syms s t Ils_0 V1 V2 V3 Ii Cs1 Cs2 Ls

% Define vc1(s)
vc1 = (Ls*Ii + (V2 + V3)/s + (V1 + V2)*Ls*(Cs1 + Cs2)*s - Ls*Ils_0) / (1 + Ls*(Cs1 + Cs2)*s^2);

% Inverse Laplace to time domain (optional)
vc1_t = ilaplace(vc1, s, t);
vc1_t = simplify(vc1_t);

% Symbolic zero-crossing time t0 for vc1(t) with solution conditions
[t0, t0_params, t0_conditions] = solve(vc1_t == 0, t, 'ReturnConditions', true);

% Symbolic capacitor current ic1(t) and its value at t0
ic1_t = simplify(Cs1 * diff(vc1_t, t));
ic1_t_at_t0 = simplify(subs(ic1_t, t, t0));

% Original numeric setup (preserved)
Ls = .67e-6;
Cs1 = 2.7e-9;
Cs2 = 2.7e-9;

V1 = 37.6;
V2 = 41.5;
V3= 219/6;
Ii = 4.14;

Vcs1_0 = 0;
Vcs2_0 = V1 + V2;
Ils_0 = 11.59;

% Numeric vc1(s) using the original parameters
vc1_numeric = (Ls*Ii + (V2 + V3)/s + (V1 + V2)*Ls*(Cs1 + Cs2)*s - Ls*Ils_0) / (1 + Ls*(Cs1 + Cs2)*s^2);

% Evaluate symbolic vc1(t) with numeric values
vc1_t_numeric = subs(vc1_t, {sym('Ls'), sym('Cs1'), sym('Cs2'), sym('V1'), sym('V2'), sym('V3'), sym('Ii'), sym('Ils_0')}, {Ls, Cs1, Cs2, V1, V2, V3, Ii, Ils_0});

% Numeric zero-crossing and capacitor current at that time
t0_numeric = vpasolve(vc1_t_numeric == 0, t, [0 1e-7]); % first positive root
ic1_t_numeric = simplify(Cs1 * diff(vc1_t_numeric, t));
ic1_t_at_t0_numeric = double(subs(ic1_t_numeric, t, t0_numeric));

% Plot vc1(t) on t in [0, 8e-8]
t_span = linspace(0, 8e-8, 500);
vc1_vals = double(subs(vc1_t_numeric, t, t_span));

figure;
plot(t_span, vc1_vals, 'LineWidth', 1.4);
grid on;
xlabel('t (s)');
ylabel('vc1(t) (V)');
title('Capacitor voltage vc1(t)');
xlim([0 8e-8]);

