clear all; close all;
config;

K = acker(A, B, sb_vals(idx_reg)*ones(1,4)); 
sim_data = cell(1,4);
legend_labels = cell(1,4);
J_o_vals = zeros(1,4);

for i = 1:4
    L = acker(A', C', so_vals(i)*ones(1,4))'; 
    % Zastosowanie wymuszonego MaxStep gwarantuje stabilność numeryczną dla szybkich biegunów
    out = sim('zad5_model.slx', 'StopTime', num2str(tkonc), 'MaxStep', krok_max);
    
    data.tout = out.tout;
    data.x = out.x;
    data.x_hat = out.x_hat;
    sim_data{i} = data;
    legend_labels{i} = sprintf('$s_o = %d$', so_vals(i));
    
    e_sum = abs(out.x(:,1) - out.x_hat(:,1)) + ...
            abs(out.x(:,2) - out.x_hat(:,2)) + ...
            abs(out.x(:,3) - out.x_hat(:,3)) + ...
            abs(out.x(:,4) - out.x_hat(:,4));
    J_o_vals(i) = trapz(out.tout, e_sum);
end

disp('Wskaźniki jakości estymacji J_o:');
for i=1:4
    fprintf('Biegun s_o = %d \t-> J_o = %.4f\n', so_vals(i), J_o_vals(i));
end

plot_estimation_errors(sim_data, legend_labels, 'zad5');