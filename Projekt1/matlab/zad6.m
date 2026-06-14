clear all; close all;
config;

K = acker(A, B, sb_vals(idx_reg)*ones(1,4)); 
L = acker(A', C', so_vals(idx_obs)*ones(1,4))'; 

% 1. Zerowe warunki
x0_obs = x0_obs_zero;
out_zero = sim('zad6_model.slx', 'StopTime', num2str(tkonc), 'MaxStep', krok_max);
data_zero.tout = out_zero.tout;
data_zero.x = out_zero.x;
data_zero.u = out_zero.u;

% 2. Niezerowe warunki
x0_obs = x0_obs_niezero;
out_niezero = sim('zad6_model.slx', 'StopTime', num2str(tkonc), 'MaxStep', krok_max);
data_niezero.tout = out_niezero.tout;
data_niezero.x = out_niezero.x;
data_niezero.u = out_niezero.u;

sim_data = {data_zero, data_niezero};

% Użycie sprintf chroni komendy LaTeXa przed "zjedzeniem" przez interpreter MATLABa
legend_labels = {sprintf('$\\hat{x}(0) = \\mathbf{0}$'), sprintf('$\\hat{x}(0) \\neq \\mathbf{0}$')};

plot_states_and_control(sim_data, legend_labels, 'zad6');