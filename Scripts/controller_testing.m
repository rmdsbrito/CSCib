%% controller_testing.m - Closed-loop LQG simulation, plant comparison & frequency analysis
close all; clearvars -except output; clc;

% Configuration
mode       = 'compare'; % 'theory' | 'plant' | 'save' | 'compare'
model_file = 'modelo_estado.mat';
Qw_gain    = 100; % Qw = Qw_gain * I
r_amp      = 75; % [deg] step amplitude
t_end      = 5; % [s] post-step window (used for steady-state metrics)
t_plot     = 2; % [s] time window displayed in plots
sigma_v    = 0.05; % [deg] measurement noise std for simulation
tau_pf     = 0.2; % [s] pre-filter time constant
u_limit    = 3; % [V] safety limit
Ts         = 0.02;

% Single-run parameters ('plant' and 'save' modes)
R_run = 250;  Rv_run = 1;  pf_run = 1;

% Experimental series matching recorded datasets
R_list  = [10 100 250 1000]; % Series 1: Rv = 1, pf = 0
Rv_list = [0.1 1 10]; % Series 2: R = 250, pf = 0
pf_base = [100 1; 250 1]; % Series 3: [R, Rv] pairs tested with pf = 0 and pf = 1

% Scope variable mapping
plant_var = 'output';
col_r = 1;  col_u = 2;  col_y = 3;

pasta    = fileparts(mfilename('fullpath'));
data_dir = fullfile(pasta, '..', 'Datasets/output_testing_L11');
addpath(data_dir);

%% Save mode
if strcmp(mode, 'save')
    if ~exist('output', 'var') || ~isstruct(output)
        error('Variable ''output'' not found in workspace.');
    end
    if ~exist(data_dir, 'dir'), mkdir(data_dir); end
    fname = sprintf('R%g_Rv%g_pf%d.mat', R_run, Rv_run, pf_run);
    save(fullfile(data_dir, fname), 'output');
    sg = output.signals.values;
    fprintf('Saved %s | Duration: %.1f s | max|u| = %.2f V\n', ...
            fname, output.time(end) - output.time(1), max(abs(sg(:, col_u))));
    return;
end

%% Load model & define metrics
M0 = load(model_file);
A = M0.A;  B = M0.B;  C = M0.C;
n  = size(A, 1);
Q  = C' * C;
Qw = Qw_gain * eye(n);
a_pf = exp(-Ts / tau_pf);

% Metrics: [rise_time(10-90%), settling_time(2%), overshoot(%), undershoot(%), ss_error(%), max|u|, std(u_ss)]
fin  = @(y) mean(y(end - floor(0.15 * numel(y)) : end));
metr = @(t, y, u) [ ...
    t(find(y >= 0.9 * fin(y), 1)) - t(find(y >= 0.1 * fin(y), 1)), ...
    t(min(max([find(abs(y - fin(y)) > 0.02 * abs(fin(y)), 1, 'last') 0]) + 1, numel(t))), ...
    max(0, (max(y) - fin(y)) / abs(fin(y)) * 100), ...
    max(0, -min(y) / abs(fin(y)) * 100), ...
    (r_amp - fin(y)) / r_amp * 100, ...
    max(abs(u)), ...
    std(u(end - floor(0.3 * numel(u)) : end)) ];

%% Build test cases matrix: [R, Rv, pf, series_id]
cases = [ R_list(:),                  ones(numel(R_list),1),      zeros(numel(R_list),1),   1*ones(numel(R_list),1);
          250*ones(numel(Rv_list),1), Rv_list(:),                 zeros(numel(Rv_list),1),  2*ones(numel(Rv_list),1);
          pf_base(:,1),               pf_base(:,2),               zeros(size(pf_base,1),1), 3*ones(size(pf_base,1),1);
          pf_base(:,1),               pf_base(:,2),               ones(size(pf_base,1),1),  3*ones(size(pf_base,1),1) ];

ser_titles = { 'Series 1: Effect of R (Rv = 1, pf = 0)', ...
               'Series 2: Effect of Rv (R = 250, pf = 0)', ...
               'Series 3: Effect of Pre-filter (pf = 0 vs pf = 1)' };

sim_cases = cases;
if strcmp(mode, 'plant'), sim_cases = [R_run, Rv_run, pf_run, 0]; end

%% Closed-loop time simulation
Nk = round(t_end / Ts) + 1;
t  = (0:Nk-1)' * Ts;
r  = r_amp * ones(Nk, 1);
rng(1);
v  = sigma_v * randn(Nk, 1);

ncase = size(sim_cases, 1);
Ysim = zeros(Nk, ncase);  Usim = zeros(Nk, ncase);

for i = 1:ncase
    R_i = sim_cases(i, 1);  Rv_i = sim_cases(i, 2);  pf_i = sim_cases(i, 3);
    K_i = dlqr(A, B, Q, R_i);
    M_i = dlqe(A, eye(n), C, Qw, Rv_i);
    N_i = [A - eye(n), B; C, 0] \ [zeros(n, 1); 1];
    Nbar_i = N_i(n + 1) + K_i * N_i(1:n);

    x = zeros(n, 1);  xh = zeros(n, 1);  u_prev = 0;  rf = 0;
    for k = 1:Nk
        rf = (pf_i == 1) * (a_pf * rf + (1 - a_pf) * r(k)) + (pf_i == 0) * r(k);
        Ysim(k, i) = C * x;
        ym = Ysim(k, i) + v(k);
        xp = A * xh + B * u_prev;
        xh = xp + M_i * (ym - C * xp);
        Usim(k, i) = -K_i * xh + Nbar_i * rf;
        x  = A * x + B * Usim(k, i);
        u_prev = Usim(k, i);
    end
end

%% Plant mode: export gains to workspace and exit
if strcmp(mode, 'plant')
    K = K_i;  Mk = M_i;  M = Mk;  Nbar = Nbar_i;
    if pf_run == 1
        num_pf = (1 - a_pf) * [1 0];  den_pf = [1 -a_pf];
    else
        num_pf = 1;  den_pf = 1;
    end
    clear output
    m = metr(t, Ysim(:, 1), Usim(:, 1));
    fprintf('Ready: R=%g, Rv=%g, pf=%d | Nbar=%.4f\n', R_run, Rv_run, pf_run, Nbar);
    fprintf('Sim metrics -> tr: %.2fs | ts: %.2fs | OS: %.1f%% | US: %.1f%% | ess: %.1f%% | max|u|: %.2fV\n', m(1:6));
    if m(6) > u_limit
        warning('Predicted max|u| = %.2f V exceeds limit (%g V).', m(6), u_limit);
    end
    return;
end

%% Load experimental step datasets
Pd = cell(ncase, 1);
if strcmp(mode, 'compare')
    for i = 1:ncase
        f = fullfile(data_dir, sprintf('R%g_Rv%g_pf%d.mat', sim_cases(i, 1:3)));
        if exist(f, 'file') ~= 2, continue; end
        S  = load(f);  X = S.out.(plant_var);
        tp = X.time(:);

        if numel(X.signals) > 1
            rp = X.signals(col_r).values(:);
            yp = X.signals(col_y).values(:);
            up = X.signals(col_u).values(:);
        else
            sg = X.signals.values;
            rp = sg(:, col_r);
            yp = sg(:, col_y);
            up = sg(:, col_u);
        end

        i0 = find(rp > 0.5 * max(rp), 1);  if isempty(i0), i0 = 1; end
        yp = yp - mean(yp(1:max(i0 - 1, 1)));
        Pd{i}.t = tp - tp(i0);  Pd{i}.y = yp;  Pd{i}.u = up;
    end
end

%% Plot 1-3: Time-domain series & metrics table
for s = 1:3
    rows = find(cases(:, 4) == s);
    col  = lines(numel(rows));
    figure('Name', ser_titles{s});
    subplot(2, 1, 1); hold on;  subplot(2, 1, 2); hold on;
    fprintf('\n%s\n', ser_titles{s});
    fprintf('     R     Rv  pf  src     tr[s]   ts[s]   OS[%%]   US[%%]  ess[%%]  max|u|[V]  std(u)[V]\n');

    for j = 1:numel(rows)
        i   = rows(j);
        lab = sprintf('R=%g, Rv=%g, pf=%d', sim_cases(i, 1:3));

        if s ~= 3
            subplot(2, 1, 1); plot(t, Ysim(:, i), '--', 'Color', col(j, :), 'DisplayName', [lab ' (sim)']);
            subplot(2, 1, 2); plot(t, Usim(:, i), '--', 'Color', col(j, :));
        end
        m = metr(t, Ysim(:, i), Usim(:, i));
        fprintf(' %6g %6g  %2d  sim   %7.2f %7.2f %7.1f %7.1f %7.1f %10.2f %10.3f\n', sim_cases(i, 1:3), m);

        if ~isempty(Pd{i})
            idx = Pd{i}.t >= 0 & Pd{i}.t <= t_end;
            plab = [lab ' (plant)'];
            if s == 3, plab = lab; end
            subplot(2, 1, 1); plot(Pd{i}.t, Pd{i}.y, '-', 'Color', col(j, :), 'DisplayName', plab);
            subplot(2, 1, 2); plot(Pd{i}.t, Pd{i}.u, '-', 'Color', col(j, :));
            m = metr(Pd{i}.t(idx), Pd{i}.y(idx), Pd{i}.u(idx));
            fprintf(' %6g %6g  %2d  plant %7.2f %7.2f %7.1f %7.1f %7.1f %10.2f %10.3f\n', sim_cases(i, 1:3), m);
        end
    end

    subplot(2, 1, 1); plot(t, r, 'k:', 'DisplayName', 'Reference'); grid on;
    xlabel('Time [s]'); ylabel('Tip angle y [deg]'); xlim([-0.2 t_plot]); legend('show', 'Location', 'best');
    subplot(2, 1, 2); grid on;
    xlabel('Time [s]'); ylabel('Control u [V]'); xlim([-0.2 t_plot]); ylim([-7.5 2.5]);
end

%% Plot 4: Closed-loop frequency response Y(z)/R(z) + experimental sine validation
R_nom = 250;  Rv_nom = 1;
K_nom = dlqr(A, B, Q, R_nom);
M_nom = dlqe(A, eye(n), C, Qw, Rv_nom);
G_sys = ss(A, B, C, 0, Ts);
N_nom = [A - eye(n), B; C, 0] \ [zeros(n, 1); 1];
Nbar_nom = N_nom(n + 1) + K_nom * N_nom(1:n);

C_fb    = ss((eye(n) - M_nom * C) * (A - B * K_nom), M_nom, K_nom, 0, Ts);
T_no_pf = Nbar_nom * feedback(G_sys, C_fb);
F_pf    = tf((1 - a_pf) * [1 0], [1 -a_pf], Ts);
T_pf    = series(F_pf, T_no_pf);

w = logspace(-1, log10(pi / Ts), 500);
[mag0, ph0] = bode(T_no_pf, w);  mag0 = squeeze(mag0);  ph0 = squeeze(ph0);
[mag1, ph1] = bode(T_pf, w);     mag1 = squeeze(mag1);  ph1 = squeeze(ph1);

bw0 = w(find(20*log10(mag0) <= -3, 1));
bw1 = w(find(20*log10(mag1) <= -3, 1));
fprintf('\nClosed-loop Bandwidth (-3 dB) [R=%g, Rv=%g]: No PF = %.2f rad/s | With PF = %.2f rad/s\n', ...
        R_nom, Rv_nom, bw0, bw1);

figure('Name', 'Closed-Loop Frequency Response');
subplot(2, 1, 1); semilogx(w, 20*log10(mag0), 'b-', w, 20*log10(mag1), 'r--', 'LineWidth', 1.2); hold on;
yline(-3, 'k:'); grid on; ylabel('Magnitude [dB]');
legend('Without pre-filter (pf=0)', 'With pre-filter (pf=1)', '-3 dB', 'Location', 'best');
title(sprintf('Closed-Loop Frequency Response Y(z)/R(z) (R=%g, Rv=%g)', R_nom, Rv_nom));

subplot(2, 1, 2); semilogx(w, ph0, 'b-', w, ph1, 'r--', 'LineWidth', 1.2); hold on;
grid on; xlabel('Frequency [rad/s]'); ylabel('Phase [deg]');

sine_file = fullfile(data_dir, 'R100_Rv1_pf0_sine.mat');
if exist(sine_file, 'file') == 2
    Ss = load(sine_file);  Xs = Ss.out.(plant_var);
    ts = Xs.time(:);
    if numel(Xs.signals) > 1
        rs = Xs.signals(col_r).values(:);
        ys = Xs.signals(col_y).values(:) - mean(Xs.signals(col_y).values(:));
    else
        sgs = Xs.signals.values;
        rs = sgs(:, col_r);
        ys = sgs(:, col_y) - mean(sgs(:, col_y));
    end
    idx_ss = ts > 0.3 * ts(end);
    fs = 1 / Ts;  Nfft = 2^nextpow2(sum(idx_ss));
    Rfft = fft(rs(idx_ss), Nfft);  Yfft = fft(ys(idx_ss), Nfft);
    [~, k_pk] = max(abs(Rfft(2:Nfft/2)));  k_pk = k_pk + 1;
    w_exp = 2 * pi * (k_pk - 1) * fs / Nfft;
    H_exp = Yfft(k_pk) / Rfft(k_pk);
    subplot(2, 1, 1); plot(w_exp, 20*log10(abs(H_exp)), 'ko', 'MarkerFaceColor', 'g', 'DisplayName', 'Plant sine (R=100, pf=0)');
    subplot(2, 1, 2); plot(w_exp, angle(H_exp)*180/pi, 'ko', 'MarkerFaceColor', 'g');
end

%% Plot 5: Loop-Gain Bode & LTR comparison (LQR vs LQG)
L_lqr = ss(A, B, K_nom, 0, Ts);
figure('Name', 'Loop-Gain & LTR');
[Gm_lq, Pm_lq] = margin(L_lqr);
bode(L_lqr, 'k--', w); hold on;
leg_str = {sprintf('LQR (GM=%.1f dB, PM=%.1f deg)', 20*log10(Gm_lq), Pm_lq)};

for Rv_test = Rv_list
    M_t = dlqe(A, eye(n), C, Qw, Rv_test);
    C_t = ss((eye(n) - M_t * C) * (A - B * K_nom), M_t, K_nom, 0, Ts);
    L_t = series(C_t, G_sys);
    [Gm_t, Pm_t] = margin(L_t);
    bode(L_t, w);
    leg_str{end+1} = sprintf('LQG Rv=%g (GM=%.1f dB, PM=%.1f deg)', Rv_test, 20*log10(Gm_t), Pm_t);
end
grid on; title(sprintf('Loop-Gain L(z) and LTR (R=%g)', R_nom));
legend(leg_str, 'Location', 'best');