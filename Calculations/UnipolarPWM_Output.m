% UnipolarPWM_Output.m
% Generates the single-phase unipolar PWM line voltage and its spectrum.

% Load component data (kept for reference of filter values, etc.)
Parasitics;

% Modulation and simulation parameters
if exist('Vbus','var')
    Vdc = double(Vbus);
else
    Vdc = 400;
end
if exist('fac','var')
    f_ac = double(fac);
else
    f_ac = 50;
end
if exist('fsw','var')
    f_sw = double(fsw);
else
    f_sw = 100e3;
end
if exist('Vac','var')
    Vout_rms = double(Vac);
else
    Vout_rms = 230;
end
if exist('tr','var')
    tr_val = double(tr);
else
    tr_val = 0;
end
if exist('tf','var')
    tf_val = double(tf);
else
    tf_val = 0;
end
m_a = min(1, sqrt(2) * Vout_rms / Vdc); % modulation index (peak)

% --- Time-domain waveform: moderate sampling over several cycles ----------
cycles_time = 4;       % number of line cycles to display
oversample_time = 60;  % carrier samples per switching period
edge_target_samples = 40; % desired samples across rise/fall
min_edge_time = min(tr_val, tf_val);
if min_edge_time > 0
    desired_dt = min_edge_time / edge_target_samples;
    oversample_time = max(oversample_time, ceil((1/f_sw) / desired_dt));
end
dt_time = 1/(f_sw * oversample_time);
t_time = 0:dt_time:(cycles_time / f_ac) - dt_time;
[v_ab_time_raw, ~, ~] = unipolarPWMlineVoltage(t_time, Vdc, m_a, f_ac, f_sw);
v_ab_time = applyEdgeSlew(v_ab_time_raw, dt_time, tr_val, tf_val);

figure;
plot(t_time * 1e3, v_ab_time, 'LineWidth', 1.2);
xlabel('Time [ms]');
ylabel('v_{ab} [V]');
title('Single-phase unipolar PWM line voltage');
grid on;

zoom_window = max(5/f_sw, tr_val + tf_val);
if zoom_window > 0
    idx_zoom = t_time <= zoom_window;
    figure;
    plot(t_time(idx_zoom) * 1e6, v_ab_time(idx_zoom), 'LineWidth', 1.5);
    xlabel('Time [\mus]');
    ylabel('v_{ab} [V]');
    title(sprintf('Zoomed v_{ab}(t) over first %.1f \\mus', zoom_window*1e6));
    grid on;
end

% --- High-resolution waveform for spectrum analysis -----------------------
cycles_fft = 1;                        % simulate one line cycle
freq_span_max = 100e6;                 % desired span (Hz)
oversample_fft = max(ceil(2 * freq_span_max / f_sw), oversample_time);
dt_fft = 1/(f_sw * oversample_fft);
t_fft = 0:dt_fft:(cycles_fft / f_ac) - dt_fft;
[v_ab_fft_raw, ~, ~] = unipolarPWMlineVoltage(t_fft, Vdc, m_a, f_ac, f_sw);
v_ab_fft = applyEdgeSlew(v_ab_fft_raw, dt_fft, tr_val, tf_val);

% Frequency spectrum (magnitude)
N_fft = numel(v_ab_fft);
V_fft = fft(v_ab_fft);
n_pos = floor(N_fft/2);
freq = (0:n_pos-1) / (N_fft * dt_fft);
V_spec = (2/N_fft) * V_fft(1:n_pos);
mag = abs(V_spec);

figure;
semilogx(freq, mag, 'LineWidth', 1.2, 'DisplayName', '|V_{ab}(f)|');
xlim([10, 1e8]);
xlabel('Frequency [Hz]');
ylabel('|V_{ab}(f)| [V]');
title('Magnitude spectrum of unipolar PWM output voltage');
grid on;

% Highlight fundamental and carrier frequencies
hold on;
[~, idx_fund] = min(abs(freq - f_ac));
[~, idx_carrier] = min(abs(freq - f_sw));
plot(freq(idx_fund), mag(idx_fund), 'ro', 'MarkerSize', 6, 'DisplayName', 'f_{ac}');
plot(freq(idx_carrier), mag(idx_carrier), 'ko', 'MarkerSize', 6, 'DisplayName', 'f_{sw}');
legend show;

% Apply series network impedance to obtain current spectrum |I_z(f)|
omega_vec = 2*pi*freq;
if exist('L_g','var')
    L_g_local = double(L_g);
else
    L_g_local = 0;
end
if exist('r_g','var')
    R_g_local = double(r_g);
else
    R_g_local = 0;
end
if exist('Zac','var')
    Zac_local = double(Zac);
else
    Zac_local = inf;
end
if exist('l_lt1','var')
    l_lt_local = double(l_lt1);
else
    l_lt_local = 0;
end
if exist('L_fb','var')
    L_fb_local = double(L_fb);
else
    L_fb_local = 0;
end
if exist('r_fb','var')
    r_fb_local = double(r_fb);
else
    r_fb_local = 0;
end
if exist('c_fb','var')
    c_fb_local = double(c_fb);
else
    c_fb_local = 0;
end
if exist('L_f1','var')
    L_f1_local = double(L_f1);
else
    L_f1_local = 0;
end
if exist('r_Lf1','var')
    r_Lf1_local = double(r_Lf1);
else
    r_Lf1_local = 0;
end
if exist('c_Lf1','var')
    c_Lf1_local = double(c_Lf1);
else
    c_Lf1_local = 0;
end
if exist('C_fb','var')
    C_fb_local = double(C_fb);
else
    C_fb_local = 0;
end
if exist('r_cfb','var')
    r_cfb_local = double(r_cfb);
else
    r_cfb_local = 0;
end
if exist('l_cfb','var')
    l_cfb_local = double(l_cfb);
else
    l_cfb_local = 0;
end
if exist('C_f','var')
    C_f_local = double(C_f);
else
    C_f_local = 0;
end
if exist('r_cf','var')
    r_cf_local = double(r_cf);
else
    r_cf_local = 0;
end
if exist('l_cf','var')
    l_cf_local = double(l_cf);
else
    l_cf_local = 0;
end

[f_res_network, ~] = computeNetworkResonance(l_lt_local, L_fb_local, r_fb_local, c_fb_local, ...
    L_f1_local, r_Lf1_local, c_Lf1_local, C_fb_local, r_cfb_local, l_cfb_local, ...
    C_f_local, r_cf_local, l_cf_local, L_g_local, R_g_local, Zac_local, f_ac);

[Z_total_freq, Z_caps_freq, Z_gridBranch_freq] = seriesNetworkImpedanceArray(omega_vec, ...
    l_lt_local, L_fb_local, r_fb_local, c_fb_local, ...
    L_f1_local, r_Lf1_local, c_Lf1_local, C_fb_local, r_cfb_local, l_cfb_local, ...
    C_f_local, r_cf_local, l_cf_local, L_g_local, R_g_local, Zac_local, f_ac);
I_spec = V_spec ./ Z_total_freq;
mag_I = abs(I_spec);
if ~isempty(mag_I)
    mag_I(1) = 0; % remove DC artifact
end

figure;
semilogx(freq, mag_I, 'LineWidth', 1.2, 'DisplayName', '|I_{z}(f)|');
xlim([10, 1e8]);
xlabel('Frequency [Hz]');
ylabel('|I_{z}(f)| [A]');
title('Magnitude spectrum of current through series network');
grid on;
legend show;

% Current through L_g branch (I_g spectrum)
V_parallel_spec = I_spec .* Z_caps_freq;
Ig_spec = V_parallel_spec ./ Z_gridBranch_freq;
Ig_spec(abs(Z_gridBranch_freq) < eps) = 0;
mag_Ig = abs(Ig_spec);
if ~isempty(mag_Ig)
    mag_Ig(1) = 0;
end

f_low = max(f_sw/2, 10);
f_high = 100e6;
mask_hf = (freq >= f_low) & (freq <= f_high);

figure;
semilogx(freq(mask_hf), mag_Ig(mask_hf), 'LineWidth', 1.2, 'DisplayName', '|I_{g}(f)|');
xlim([f_low, f_high]);
xlabel('Frequency [Hz]');
ylabel('|I_{g}(f)| [A]');
title(sprintf('|I_{g}(f)| spectrum (%.0f Hz - %.0f Hz)', f_low, f_high));
grid on;
legend show;

% THD of Ig over specified range relative to fundamental at f_ac
[~, idx_fund_Ig] = min(abs(freq - f_ac));
I_fund_rms = abs(Ig_spec(idx_fund_Ig)) / sqrt(2);
Ig_band_rms = norm(Ig_spec(mask_hf) / sqrt(2));
if I_fund_rms > 0
    THD_Ig = Ig_band_rms / I_fund_rms;
else
    THD_Ig = NaN;
end
fprintf('THD of I_g over [%.0f Hz, %.0f Hz]: %.4f (%.2f%%)\n', ...
    f_low, f_high, THD_Ig, THD_Ig*100);

function [v_ab, v_an, v_bn] = unipolarPWMlineVoltage(t, Vdc, m_a, f_ac, f_sw)
    v_ref = m_a * sin(2*pi*f_ac*t);
    carrier = sawtooth(2*pi*f_sw*t, 0.5);
    S_a = v_ref >= carrier;
    S_b = -v_ref >= carrier;
    v_an = 0.5 * Vdc * (2*S_a - 1);
    v_bn = 0.5 * Vdc * (2*S_b - 1);
    v_ab = v_an - v_bn;
end

function [Z_total, Z_caps, Z_gridBranch] = seriesNetworkImpedanceArray(omega, l_lt, L_fb, r_fb, c_fb, ...
    L_f1, r_Lf1, c_Lf1, C_fb, r_cfb, l_cfb, C_f, r_cf, l_cf, L_g, R_g, Zac, f_threshold)

    if nargin < 18 || isempty(f_threshold)
        f_threshold = 0;
    end
    Z_Llt = 1i .* omega .* l_lt;
    Z_Lfb = Z_ferriteBead(omega, L_fb, r_fb, c_fb);
    Z_Lf1 = Z_powerInductor(omega, L_f1, r_Lf1, c_Lf1);
    Z_Cfb = Z_bypassCap(omega, C_fb, r_cfb, l_cfb);
    Z_Cf  = Z_bypassCap(omega, C_f, r_cf, l_cf);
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
    Y = 1./R + 1./(1i*omega*L) + 1i*omega*C;
    Z = 1./Y;
end

function Z = Z_powerInductor(omega, L, R, C)
    Z_series = R + 1i*omega*L;
    Y = 1./Z_series + 1i*omega*C;
    Z = 1./Y;
end

function Z = Z_bypassCap(omega, C, R, L)
    Z = R + 1i*omega*L + 1./(1i*omega*C);
end

function v_out = applyEdgeSlew(v_in, dt, tr, tf)
    if isempty(v_in) || (tr <= 0 && tf <= 0)
        v_out = v_in;
        return;
    end
    is_row = isrow(v_in);
    v = v_in(:);
    N = numel(v);
    v_out = v;
    idx = 1;
    while idx < N
        delta = v(idx+1) - v(idx);
        if delta == 0
            idx = idx + 1;
            continue;
        end
        edge_time = tr;
        if delta < 0
            edge_time = tf;
        end
        if edge_time <= 0
            idx = idx + 1;
            continue;
        end
        samples = max(1, round(edge_time / dt));
        idx_end = min(N, idx + samples);
        ramp = linspace(v_out(idx), v(idx+1), idx_end - idx + 1).';
        v_out(idx:idx_end) = ramp;
        idx = idx_end;
    end
    if is_row
        v_out = v_out.';
    end
end

function [f_res, Z_mag] = computeNetworkResonance(l_lt, L_fb, r_fb, c_fb, ...
    L_f1, r_Lf1, c_Lf1, C_fb, r_cfb, l_cfb, C_f, r_cf, l_cf, L_g, R_g, Zac, f_threshold)

    if nargin < 18 || isempty(f_threshold) || f_threshold <= 0
        f_start = 100;
    else
        f_start = f_threshold / 2;
    end
    f_start = max(f_start, eps);
    f_sweep = logspace(log10(f_start), 9, 4000);
    omega_sweep = 2*pi*f_sweep;
    [Z_total, ~, ~] = seriesNetworkImpedanceArray(omega_sweep, l_lt, L_fb, r_fb, c_fb, ...
        L_f1, r_Lf1, c_Lf1, C_fb, r_cfb, l_cfb, C_f, r_cf, l_cf, L_g, R_g, Zac, f_threshold);
    Z_mag = abs(Z_total);
    [~, idx_min] = min(Z_mag);
    f_res = f_sweep(idx_min);
end
