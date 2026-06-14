function plot_estimation_errors(data_cell, legend_labels, file_prefix)
    for i = 1:4
        fig = figure; 
        hold on; grid on; 
        set(gca, 'YScale', 'log');
        
        for j = 1:length(data_cell)
            err = abs(data_cell{j}.x(:, i) - data_cell{j}.x_hat(:, i));
            plot(data_cell{j}.tout, err + eps, 'LineWidth', 1.5); 
        end
        
        xlabel('$t$, s');
        ylabel(sprintf('$|x_%d(t) - \\hat{x}_%d(t)|$', i, i));
        legend(legend_labels, 'Location', 'best');
        
        zapisz_wykres(fig, sprintf('%s_e%d.pdf', file_prefix, i));
    end
end