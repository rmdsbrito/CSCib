%% controller_testing.m  -  L10-L13: testing of the many parameters of the model
%
% This script aims to test the many parameters decided upon along the many
% lab sessions that were iterated (or not) in closed loop, in the real
% plant instead of the model-based generation of results. The different
% modes of this file are the following:
%   'theory'  : simulates the LQG for the cases of the three L11 series
%               (R, Rv, pre-filter) and plots them. No plant needed.
%   'plant'   : prepares K, Mk (=M), Nbar for ONE case (R_run, Rv_run, pf_run)
%               in the workspace, to be used by the Simulink model, and shows
%               what the simulation predicts (safety check before the run).
%   'save'    : after the Simulink run, saves the Scope variable 'output'
%               with a systematic file name.
%   'compare' : like 'theory', and overlays the saved plant runs.
%
% Pre-filter: pf = 1 passes the reference through a first-order low-pass
% (time constant tau_pf); pf = 0 sends the step straight in.
% Nbar (the gain that makes r->y = 1) is ALWAYS used, with or without pre-filter.

close all; clc;
clearvars -except output; % keeps the Scope variable between runs

% Constants -------------------------------------------------------------
mode = 'plant';                   % 'theory' | 'plant' | 'save' | 'compare'

Kp = -36;  Ke = 4.46;

model_file = 'modelo_estado.mat';  % saved by L7
Qw_gain  = 100;                    % Qw = Qw_gain * I
r_amp    = 20;                     % [deg] reference step
t_end    = 5;                      % [s] time shown after the step
sigma_v  = 0.05;                    % [deg] simulated measurement noise (with 0 the estimator is
                                   %       perfect and Rv has no visible effect)
tau_pf   = 0.2;                    % [s] time constant of the reference low-pass (match your Simulink filter)
u_limit  = 3;                      % [V] limit agreed with the staff (warning only)
bias_theta = 10;

% Case used for 'plant' and 'save'
R_run = 100;  Rv_run = 1;  pf_run = 1;
 
% The three L11 series (baseline = R0, Rv0)
R0 = 100;  Rv0 = 1;
R_list  = [10 100 1000];
Rv_list = [0.1 1 10];
 
% Plant data: variable and columns of the Scope (adjust to your Simulink model)
plant_var = 'output';
col_r = 1;  col_y = 2;  col_u = 3;
 
pasta = fileparts(mfilename('fullpath'));
addpath(fullfile(pasta, '..', 'Datasets'));
data_dir = fullfile(pasta, '..', 'Datasets');
 
%% Mode 'save': store the last plant run and stop ---------------------------
if strcmp(mode, 'save')
    if ~exist('output', 'var') || ~isstruct(output)
        error('No Scope variable ''output'' in the workspace. Run the Simulink model first.');
    end
    if ~exist(data_dir, 'dir'), mkdir(data_dir); end
    fname = sprintf('L11_R%g_Rv%g_pf%d.mat', R_run, Rv_run, pf_run);
    save(fullfile(data_dir, fname), 'output');
    sg = output.signals.values;
    fprintf('Saved %s\n', fname);
    fprintf('  duration: %.1f s | columns: %d | max|u| = %.2f V\n', ...
            output.time(end) - output.time(1), size(sg, 2), max(abs(sg(:, col_u))));
    return;
end
 
%% 1. Model --------------------------------------------------------------
M0 = load(model_file);
A = M0.A;  B = M0.B;  C = M0.C;
if isfield(M0, 'Ts_f'), Ts = M0.Ts_f; else Ts = M0.Ts; end
n  = size(A, 1);
Q  = C' * C;
Qw = Qw_gain * eye(n);
a_pf = exp(-Ts / tau_pf);          % discrete low-pass: rf(k) = a rf(k-1) + (1-a) r(k)

% Metrics: [overshoot %, settling time (2%) s, max|u| V, steady-state error %]
fin  = @(y) mean(y(end - floor(0.1 * numel(y)) : end));
metr = @(t, y, u) [ (max(y) - fin(y)) / abs(fin(y)) * 100, ...
                    t(min(max([find(abs(y - fin(y)) > 0.02 * abs(fin(y)), 1, 'last') 0]) + 1, numel(t))), ...
                    max(abs(u)), ...
                    (r_amp - fin(y)) / r_amp * 100 ];
 
%% 2. Which cases to simulate ---------------------------------------------
nR = numel(R_list);  nRv = numel(Rv_list);
%          R            Rv             pf           series
cases = [ R_list(:),      Rv0*ones(nR, 1),  ones(nR, 1),   1*ones(nR, 1);
          R0*ones(nRv,1), Rv_list(:),       ones(nRv, 1),  2*ones(nRv, 1);
          R0,             Rv0,              1,             3;
          R0,             Rv0,              0,             3 ];
ser_name = {sprintf('Series 1: R varies (Rv = %g)', Rv0), ...
            sprintf('Series 2: Rv varies (R = %g)', R0), ...
            sprintf('Series 3: pre-filter on the reference (R = %g, Rv = %g)', R0, Rv0)};
 
switch mode
    case 'plant'
        sim_cases = [R_run, Rv_run, pf_run, 0];
    case {'theory', 'compare'}
        sim_cases = cases;
    otherwise
        error('Unknown mode ''%s''.', mode);
end
 
%% 3. Simulation of the LQG loop (same equations as L9) ---------------------
% xhat(k|k-1) = A xhat(k-1|k-1) + B u(k-1)
% xhat(k|k)   = xhat(k|k-1) + M ( y(k) - C xhat(k|k-1) )
% u(k)        = -K xhat(k|k) + Nbar rf(k)      (rf = pre-filtered reference)
Nk = round(t_end / Ts) + 1;
t  = (0:Nk-1)' * Ts;
r  = r_amp * ones(Nk, 1);
rng(1);
v  = sigma_v * randn(Nk, 1);
ncase = size(sim_cases, 1);
Ysim = zeros(Nk, ncase);  Usim = zeros(Nk, ncase);
 
for i = 1:ncase
    R_i = sim_cases(i, 1);  Rv_i = sim_cases(i, 2);  pf_i = sim_cases(i, 3);
    K_i  = dlqr(A, B, Q, R_i);
    M_i  = dlqe(A, eye(n), C, Qw, Rv_i);
    N_i  = [A - eye(n), B; C, 0] \ [zeros(n, 1); 1];
    Nbar_i = N_i(n + 1) + K_i * N_i(1:n);
 
    x = zeros(n, 1);  xh = zeros(n, 1);  u_prev = 0;  rf = 0;
    for k = 1:Nk
        if pf_i == 1, rf = a_pf * rf + (1 - a_pf) * r(k); else rf = r(k); end   % pre-filter
        Ysim(k, i) = C * x;
        ym = Ysim(k, i) + v(k);
        xp = A * xh + B * u_prev;
        xh = xp + M_i * (ym - C * xp);
        Usim(k, i) = -K_i * xh + Nbar_i * rf;
        x  = A * x + B * Usim(k, i);
        u_prev = Usim(k, i);
    end
end
 
%% 4. Mode 'plant': prepare the Simulink workspace and stop ----------------
if strcmp(mode, 'plant')
    K = K_i;  Mk = M_i;  M = Mk;  Nbar = Nbar_i;      % names used by the Simulink model
    if pf_run == 1                                    % pre-filter as a Discrete Transfer Fcn block
        num_pf = (1 - a_pf) * [1 0];  den_pf = [1 -a_pf];
    else
        num_pf = 1;  den_pf = 1;                      % pass-through (no pre-filter)
    end
    clear output                                       % no stale data from a previous run
    m = metr(t, Ysim(:, 1), Usim(:, 1));
    fprintf('Case: R = %g, Rv = %g, pre-filter = %d\n', R_run, Rv_run, pf_run);
    fprintf('Nbar = %.4f | pre-filter: %s (tau_pf = %g s)\n', Nbar, mat2str(pf_run == 1), tau_pf);
    fprintf('Predicted by the simulation: overshoot %.1f %% | settling %.2f s | max|u| %.2f V | ss error %.1f %%\n', m);
    if m(3) > u_limit
        fprintf('WARNING: predicted max|u| = %.2f V is above the limit (%g V). Do not run like this.\n', m(3), u_limit);
    end
    fprintf('\nIn Simulink: Step = %g deg, fixed-step Ts, then run. Afterwards set mode = ''save''.\n', r_amp);
    return;
end
 
%% 5. Plant data (only in 'compare') ----------------------------------------
Pd = cell(ncase, 1);
if strcmp(mode, 'compare')
    for i = 1:ncase
        f = fullfile(data_dir, sprintf('L11_R%g_Rv%g_pf%d.mat', sim_cases(i, 1:3)));
        if exist(f, 'file') ~= 2
            fprintf('No plant data for R=%g, Rv=%g, pf=%d\n', sim_cases(i, 1:3));
            continue;
        end
        S  = load(f);
        X  = S.(plant_var);
        tp = X.time(:);  sg = X.signals.values;
        rp = sg(:, col_r);  yp = sg(:, col_y);  up = sg(:, col_u);
        i0 = find(rp > 0.5 * max(rp), 1);               % instant of the reference step
        if isempty(i0), i0 = 1; end
        yp = yp - mean(yp(1:max(i0 - 1, 1)));           % remove the sensor offset before the step
        Pd{i}.t = tp - tp(i0);  Pd{i}.y = yp;  Pd{i}.u = up;
    end
end
 
%% 6. Plots and tables, one figure per series -------------------------------
for s = 1:3
    rows = find(cases(:, 4) == s);
    col  = lines(numel(rows));
    figure('Name', ser_name{s});
    subplot(2, 1, 1); hold on;
    subplot(2, 1, 2); hold on;
    fprintf('\n%s\n', ser_name{s});
    fprintf('     R     Rv   pf  src    overshoot[%%]  settling[s]  max|u|[V]  ss error[%%]\n');
 
    for j = 1:numel(rows)
        i   = rows(j);
        lab = sprintf('R=%g, Rv=%g, pf=%d', sim_cases(i, 1:3));
 
        subplot(2, 1, 1); plot(t, Ysim(:, i), '--', 'Color', col(j, :), 'DisplayName', [lab ' (sim)']);
        subplot(2, 1, 2); plot(t, Usim(:, i), '--', 'Color', col(j, :));
        m = metr(t, Ysim(:, i), Usim(:, i));
        fprintf(' %6g %6g  %2d  sim   %12.1f %12.2f %10.2f %12.1f\n', sim_cases(i, 1:3), m);
 
        if ~isempty(Pd{i})
            idx = Pd{i}.t >= 0 & Pd{i}.t <= t_end;
            subplot(2, 1, 1); plot(Pd{i}.t, Pd{i}.y, '-', 'Color', col(j, :), 'DisplayName', [lab ' (plant)']);
            subplot(2, 1, 2); plot(Pd{i}.t, Pd{i}.u, '-', 'Color', col(j, :));
            m = metr(Pd{i}.t(idx), Pd{i}.y(idx), Pd{i}.u(idx));
            fprintf(' %6g %6g  %2d  plant %12.1f %12.2f %10.2f %12.1f\n', sim_cases(i, 1:3), m);
        end
    end
 
    subplot(2, 1, 1);
    plot(t, r, 'k:', 'DisplayName', 'reference'); grid on;
    xlabel('Time [s]'); ylabel('y [deg]'); xlim([-0.5 t_end]);
    legend('show'); title(ser_name{s});
    subplot(2, 1, 2); grid on;
    xlabel('Time [s]'); ylabel('u [V]'); xlim([-0.5 t_end]);
end
