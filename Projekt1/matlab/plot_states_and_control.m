function plot_states_and_control(data_cell, legend_labels, file_prefix)
    for i = 1:4
        fig = figure; 
        hold on; grid on;
        for j = 1:length(data_cell)
            plot(data_cell{j}.tout, data_cell{j}.x(:, i), 'LineWidth', 1.5);
        end
        xlabel('$t$, s');
        ylabel(sprintf('$x_%d(t)$', i));
        legend(legend_labels, 'Location', 'best');
        
        zapisz_wykres(fig, sprintf('%s_x%d.pdf', file_prefix, i));
    end
    
    fig = figure; 
    hold on; grid on;
    for j = 1:length(data_cell)
        plot(data_cell{j}.tout, data_cell{j}.u, 'LineWidth', 1.5);
    end
    xlabel('$t$, s');
    ylabel('$u(t)$');
    legend(legend_labels, 'Location', 'best');
    
    zapisz_wykres(fig, sprintf('%s_u.pdf', file_prefix));
end