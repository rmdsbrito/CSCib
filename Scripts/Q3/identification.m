%% identification.m ------------------------------------------------------
% This script contains all the necessary steps for the identification of
% the ARMAX model, such as the processing of the plant data recording in
% .mat files, followed by an iteration of the polynomial orders of the
% model and finally the identification of the system itself. Lastly, the
% state-space matrices are calculated.

clear; close all; clc;

%% Collection of identification data --------------------------------------
% Datasets folder (one level up from this script, in ../Datasets)
folder = fileparts(mfilename('fullpath'));
addpath(fullfile(folder, '..', 'Datasets'));
% Datasets to verify the model
dataset = {'L04_1v_good_v.mat', 'L04_1.25v.mat', 'PRBS_0.8v_0.4f.mat', 'L04_2v.mat', 'SW_0.2v_0.4f.mat'};  
Ts = 0.02;        
col_u = 1;        
col_theta = 2;    
col_alpha = 3;

% Gains defined in L2/L3
Ke = 4.57;
Kp = -36;

% Filter parameter
af = 0.8;

%%  Verification ---------------------------------------------------------------------
% Cycle for the graphs
for k = 1:numel(dataset)
    S = load(dataset{k});
    X = S.input;                      
    t = X.time(:);
    sigs = X.signals.values;

    % Graphs
    figure('Name', dataset{k});

    subplot(3,1,1);
    plot(t, sigs(:, col_u)); grid on;
    title(dataset{k}, 'Interpreter', 'none');
    xlabel('Time [s]'); ylabel('u [V]');

    subplot(3,1,2);
    plot(t, sigs(:, col_theta)); grid on;
    xlabel('Time [s]'); ylabel('\theta_e [V]');

    subplot(3,1,3);
    plot(t, sigs(:, col_alpha)); grid on;
    xlabel('Time [s]'); ylabel('\alpha_e [V]');
    
end

%% Processing of the ARMAX model ------------------------------------------
t_dis = 10; % The first 10s are to be avoided (transitory)
file = 'PRBS_0.8v_0.4f.mat';

% Loading Data
[tt, u, yf] = loading(file, col_u, col_theta, ... 
    col_alpha, Kp, Ke, af, t_dis); 

% Choice of the model orders (iterated based on the printed table)
na = 2; % AR part
nb = 4; % X part
nc = 2 ; % MA part
nk = 1; % pure delay

% Figure
figure('Name', 'Processed Data');
subplot(2,1,1); plot(tt, u); grid on;
xlabel('Time [s]'); ylabel('u (detrended) [V]');
subplot(2,1,2); plot(tt, yf); grid on;
xlabel('Time [s]'); ylabel('differentiated, filtered y [deg]');

% Model fitting function
fit = @(y, ys) 100 * (1 - norm(y - ys) / norm(y - mean(y))); % Definition of the fitting function
z = iddata(yf, u, Ts); % Necessary to save Ts         
opt = armaxOptions('Display', 'off');

% Sweep cycle
fprintf('\n  na  nb  nc | fit [%%]\n');
fprintf('--------------------\n');
res = [];
for na_i = 1:4
    for nb_i = 1:4
        th_i = armax(z, [na_i nb_i na_i nk], opt); % nc = na
        [den_i, num_i] = polydata(th_i);
        ys_i = filter(num_i, den_i, u); % Getting the value 
        fitting = fit(yf, ys_i);
        if fitting > 0 && fitting < 100
            fprintf(' %3d %3d %3d | %6.1f\n', na_i, nb_i, na_i, fitting);
        else
            fprintf(' %3d %3d %3d | %6.1f\n', na_i, nb_i, na_i, NaN);
        end
    end
end

% Creation of the definitive ARMAX model
th = armax(z, [na nb nc nk], opt);
fprintf("\n");
disp(th);
[den_armax , num_armax] = polydata(th);        

ys = filter(num_armax, den_armax, u);
fprintf('\nFinal model fitting (na=%d nb=%d nc=%d): %.1f %%\n', na, nb, nc, fit(yf, ys));

% Database plot
figure('Name', 'Model vs Data');
plot(tt, yf, tt, ys); grid on;
xlabel('Time [s]'); ylabel('differentiated angle [deg]');
legend('data', 'model');

% Zoomed Data plot
figure('Name', 'Model vs Data');
plot(tt, yf, tt, ys); grid on;
xlabel('Time [s]'); ylabel('differentiated angle [deg]');
xlim([15 17]);
legend('data', 'model');

%% State-space model -----------------------------------------------------
% Adding the integrator
den_int = conv(den_armax, [1 -1]);
[num,den] = eqtflength (num_armax, den_int);

% Calculating the state-space matrices
[A, B, C, D] = tf2ss(num, den);   % x(k+1)=Ax+Bu ; y=Cx+Du
sys = ss(A, B, C, D, Ts);

% Printing the state-space matrices
fprintf('\nState-space matrices (n = %d):\n', size(A, 1))
disp('A ='); disp(A);
disp('B ='); disp(B);
disp('C ='); disp(C);
disp('D ='); disp(D);

% Confirming the asymptotic stability of the system with and without the 
% integrator
fprintf("ARMAX poles:\n");
disp(abs(roots(den_armax)));
fprintf("State-space poles:\n");
disp(abs(roots(den)));

%% Validation of the state-space model ------------------------------------
% Processing of the validation data-set
val_file = 'L04_1v_good_v.mat';
[tt_val, u_v, yf_v] = loading(val_file, col_u, col_theta, ... 
    col_alpha, Kp, Ke, af, t_dis);  

% Comparison to the u_v passed through the model and filtered
ys_v = filter(num_armax, den_armax, u_v);
fprintf('\nFIT DE validation: %.1f %%\n', fit(yf_v, ys_v));

% Plotting of the validation data x model
figure('Name', 'Validation of the model');
plot(tt_val, yf_v, tt_val, ys_v); grid on; 
xlabel('Time [s]'); ylabel('differentiated angle [deg]');
legend('data (validation)', 'model');
title('Validation dataset (not used for identification)');

% Plotting of the simulated system answer to a step input function.
figure('Name', 'Degrau');
tsim = 0:Ts:5;
step(sys, tsim); grid on;
xlabel('Time'); ylabel('Angle [deg]');
title('Step response of the identified model (u = 1 V)');

% Bode plot - frequency response 
figure('Name', 'Bode');
bode(sys); grid on;

figure('Name', 'Polos e zeros');
pzmap(sys); grid on;
fprintf('\nZeros do modelo:\n'); disp(tzero(sys));

%% Review of the chosen identification parameters

ficheiro_ident = 'PRBS_0.8v_0.4f.mat';
ficheiro_valid = 'SW_1v_0.4f.mat';
t_descarta = 10; %[s]

% Config of the output files
scriptFolder = fileparts(mfilename('fullpath'));
outputFolder = fullfile(scriptFolder, 'Output');
if ~exist(outputFolder, 'dir')
    mkdir(outputFolder);
end

% Parameters to be iterated
lista_af = [0.6 0.7 0.8 0.9]; % filter poles (changing the cutoff frequency)
lista_ts = [1 2]; % sampling times
lista_na = 2:4;
lista_nb = 1:3;

% Final Configuration - Chosen after seeing the final results
af_f = 0.8;
dec_f = 1;
na_f = 4; nb_f = 3; nc_f = 4;

fit = @(y, ys) 100 * (1 - norm(y - ys) / norm(y - mean(y)));
opt = armaxOptions('Display', 'off');

% Loading all the datasets
ficheiros = {ficheiro_ident, ficheiro_valid};
for k = 1:2
    S = load(ficheiros{k});
    X = S.input;
    t = X.time(:);
    sigs = X.signals.values;
    thetae = sigs(:, col_theta);
    alphae = sigs(:, col_alpha);
    saltos = [0; diff(thetae)];
    thetae = thetae - 10 * cumsum(round(saltos / 10)); % removes jumps from the plot
    dat(k).t = t;
    dat(k).u = sigs(:, col_u);
    dat(k).y = thetae * Kp + alphae * Ke;
end

% Comparing different combinations
res = []; n_instaveis = 0;
for af_i = lista_af
    for dec_i = lista_ts
        Ts_i = Ts * dec_i;
        Afilt = [1 -af_i];
        Bfilt = (1 - af_i) * [1 -1];
        for k = 1:2
            tk = dat(k).t(1:dec_i:end);
            yk = filter(Bfilt, Afilt, dat(k).y(1:dec_i:end));
            uk = dat(k).u(1:dec_i:end);
            idx = tk >= tk(1) + t_descarta;
            Y{k} = yk(idx);
            U{k} = uk(idx) - mean(uk(idx));
        end
        z_i = iddata(Y{1}, U{1}, Ts_i);
        for na_i = lista_na
            for nb_i = lista_nb
                try
                    th_i = armax(z_i, [na_i nb_i na_i nk], opt);
                    if any(abs(roots(th_i.A)) >= 1) % unstable model
                        n_instaveis = n_instaveis + 1;
                        continue;
                    end
                    f_id = fit(Y{1}, filter(th_i.B, th_i.A, U{1}));
                    f_val = fit(Y{2}, filter(th_i.B, th_i.A, U{2}));
                    res = [res; af_i Ts_i na_i nb_i na_i f_id f_val];
                catch
                end
            end
        end
    end
end

[~, ix] = sort(res(:, 7), 'descend'); % validations in order of fitting score
res = res(ix, :);
n_show = min(20, size(res, 1));
fprintf('\nTOP %d configs (ordered by fitting score)\n', n_show);
fprintf('  af    Ts[s]  na  nb  nc | fit ident [%%] | fit valid [%%]\n');
fprintf('------------------------------------------------------------\n');
fprintf(' %.2f   %.3f  %2d  %2d  %2d | %13.1f | %12.1f\n', res(1:n_show, :)');
fprintf('(%d unstable iterations)\n', n_instaveis);

save(fullfile(scriptFolder, 'fits_L7.mat'), 'res');

% Final model
Ts_f = Ts * dec_f;
Afilt = [1 -af_f];
Bfilt = (1 - af_f) * [1 -1];
tt_f = cell(1, 2);
for k = 1:2
    tk = dat(k).t(1:dec_f:end);
    yk = filter(Bfilt, Afilt, dat(k).y(1:dec_f:end));
    uk = dat(k).u(1:dec_f:end);
    idx = tk >= tk(1) + t_descarta;
    tt_f{k} = tk(idx);
    Y{k} = yk(idx);
    U{k} = uk(idx) - mean(uk(idx));
end

th = armax(iddata(Y{1}, U{1}, Ts_f), [na_f nb_f nc_f nk], opt);
disp(th);
A1 = th.A; B1 = th.B;
fprintf('Fitting identification: %.1f %% | Fitting validation: %.1f %%\n', ...
        fit(Y{1}, filter(B1, A1, U{1})), fit(Y{2}, filter(B1, A1, U{2})));

% Replacing the integrator and converting the model into state-space
den_int = conv(A1, [1 -1]);
num_int = [B1, zeros(1, length(den_int) - length(B1))];
[A, B, C, D] = tf2ss(num_int, den_int);
sys = ss(A, B, C, D, Ts_f);

fprintf('\nFinal State-Space model (n = %d, Ts = %.3f s):\n', size(A, 1), Ts_f);
disp('A ='); disp(A); disp('B ='); disp(B);
disp('C ='); disp(C); disp('D ='); disp(D);
fprintf('Open-loop poles:\n'); disp(eig(A));
fprintf('Open-loop pole magnitudes:\n'); disp(abs(eig(A)));
fprintf('Zeros:\n');
disp(tzero(sys));
save(fullfile(outputFolder, 'modelo_estado.mat'), 'A', 'B', 'C', 'D', 'Ts_f', 'af_f', 'dec_f', ...
     'na_f', 'nb_f', 'nc_f', 'nk', 'Kp', 'Ke');

% Graphs for Q3
f1 = figure('Name', 'validation');
plot(tt_f{2}, Y{2}, tt_f{2}, filter(B1, A1, U{2})); grid on;
xlabel('Time [s]'); ylabel('differentiated angle [deg]');
legend('data (validation)', 'model');
title('Validation dataset (not used for identification)');

f2 = figure('Name', 'Poles and Zeros'); pzmap(sys); grid on;
f3 = figure('Name', 'Bode'); bode(sys); grid on;
f4 = figure('Name', 'Step');
step(sys, 0:Ts_f:5); grid on;
xlabel('Time'); ylabel('Angle [deg]');
title('Open-loop step response of the model (u = 1 V)');

% Saving in Output
saveas(f1, fullfile(outputFolder, 'L7_validation.png'));
saveas(f2, fullfile(outputFolder, 'L7_poles_zeros.png'));
saveas(f3, fullfile(outputFolder, 'L7_bode.png'));
saveas(f4, fullfile(outputFolder, 'L7_step.png'));

% Effect of the filter pole af (data vs model) ---------------------------
af_plot = [0 lista_af];
n_af    = numel(af_plot);
res_af  = NaN(n_af, 2);                      % [fit ident, fit valid]
Tv = cell(1, n_af);  Yv = cell(1, n_af);

f5 = figure('Name', 'Effect of the filter: data vs model');
for i = 1:n_af
    [~, u_i, y_i]     = loading(ficheiro_ident, col_u, col_theta, col_alpha, ...
        Kp, Ke, af_plot(i), t_descarta);
    [t_p, u_p, y_p]   = loading(ficheiro_valid, col_u, col_theta, col_alpha, ...
        Kp, Ke, af_plot(i), t_descarta);
    Tv{i} = t_p;  Yv{i} = y_p;

    th_p = armax(iddata(y_i, u_i, Ts), [na_f nb_f nc_f nk], opt);
    if all(abs(roots(th_p.A)) < 1)           % only stable models get a fit
        ys_p = filter(th_p.B, th_p.A, u_p);
        res_af(i, :) = [fit(y_i, filter(th_p.B, th_p.A, u_i)), fit(y_p, ys_p)];
        ttl = sprintf('af = %g | validation fit %.1f %%', af_plot(i), res_af(i, 2));
    else
        ys_p = NaN(size(u_p));
        ttl  = sprintf('af = %g | unstable model', af_plot(i));
    end

    figure(f5);
    subplot(ceil(n_af / 2), 2, i);
    plot(t_p, y_p, t_p, ys_p); grid on;
    xlabel('Time [s]'); ylabel('differentiated angle [deg]');
    xlim([15, 16.5])
    title(ttl);
    if i == 1, legend('data (validation)', 'model'); end
end

% function to load the files and process the signals
function [tt, u, yf] = loading(file, col_u, col_theta, col_alpha, Kp, Ke, af, t_dis)
    S = load(file);
    X = S.input;
    t = X.time(:);
    sigs = X.signals.values;
    
    utrend = sigs(:, col_u);        
    thetae = sigs(:, col_theta);    
    alphae = sigs(:, col_alpha); 
    
    % Calculation of ytrend
    jumps = [0; diff(thetae)]; % Notices the 10V jumps at (-5V -> 5V)
    thetae = thetae - 10 * cumsum(round(jumps / 10)); % Makes thetae continuous
    ytrend = thetae * Kp + alphae * Ke;
    
    Afilt = [1 -af];
    Bfilt = (1 - af) * [1 -1];
    yf = filter(Bfilt, Afilt, ytrend); 

    idx = t >= t(1) + t_dis; % Mask for discarding the first t_dis [s]
    tt = t(idx);
    yf = yf(idx);
    u = utrend(idx) - mean(utrend(idx));
end

