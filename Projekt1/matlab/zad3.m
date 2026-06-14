clear all; close all;
config;

sim_data = cell(1,4);
legend_labels = cell(1,4);

for i = 1:4
    K = acker(A, B, sb_vals(i)*ones(1,4)); 
    out = sim('zad3_model.slx', 'StopTime', num2str(tkonc), 'MaxStep', krok_max);
    
    data.tout = out.tout;
    data.x = out.x;
    data.u = out.u;
    sim_data{i} = data;
    legend_labels{i} = sprintf('$s_b = %d$', sb_vals(i));
end

plot_states_and_control(sim_data, legend_labels, 'zad3');