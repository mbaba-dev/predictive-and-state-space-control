% --- zad7.m ---
clear all; close all;
config;

% Macierze rozszerzone (tylko do obliczeń regulatora - ZAWSZE nominalne)
A_aug = [A, zeros(4,1); -C, 0];
B_aug = [B; 0];

% Definiujemy dwa scenariusze: 1 - nominalny, 2 - z błędem modelowania
scenariusze = {'nominalny', 'z_bledem_B'};
mnozniki_B = [1.0, 1.5]; % W drugim przypadku macierz B obiektu jest o 50% większa

for s_idx = 1:2
    B_ob = B * mnozniki_B(s_idx); 
    
    if s_idx == 1
        disp('--- ZADANIE 7: Symulacja nominalna ---');
    else
        disp('--- ZADANIE 7: Symulacja z błędem modelowania (+50% macierzy B) ---');
    end

    sim_data = cell(1,3);
    legend_labels = cell(1,3);

    for i = 1:3
        K_aug = acker(A_aug, B_aug, sb_aug_vals(i)*ones(1,5));
        K_z7 = K_aug(1:4); 
        k_i = -K_aug(5);   
        
        out = sim('zad7_model.slx', 'StopTime', num2str(tkonc_z7), 'MaxStep', krok_max);
        
        data.tout = out.tout;
        data.x = out.x;
        data.y = out.y;
        data.y_zad = out.y_zad;
        data.u = out.u;
        sim_data{i} = data;
        legend_labels{i} = sprintf('$s_b = %d$', sb_aug_vals(i));
    end

    % --- RYSOWANIE WYKRESÓW DLA DANEGO SCENARIUSZA ---
    prefix = sprintf('zad7_%s', scenariusze{s_idx});

    % Stany x_1 do x_4
    for i = 1:4
        fig = figure; hold on; grid on;
        for j = 1:3
            plot(sim_data{j}.tout, sim_data{j}.x(:, i), 'LineWidth', 1.5);
        end
        xlabel('$t$, s');
        ylabel(sprintf('$x_%d(t)$', i));
        legend(legend_labels, 'Location', 'best');
        
        % Obcinanie osi dla przypadku zaburzonego, aby ustrzec się przed błędem z recenzji
        if s_idx == 2
            limits = [-2 2; -0.5 1; -0.2 0.6; -0.2 1];
            ylim(limits(i, :));
        end
        
        zapisz_wykres(fig, sprintf('%s_x%d.pdf', prefix, i));
    end

    % Wyjście y(t) i y_zad(t)
    fig = figure; hold on; grid on;
    for j = 1:3
        plot(sim_data{j}.tout, sim_data{j}.y, 'LineWidth', 1.5);
    end
    
    % Rysowanie sygnału zadanego 4-tym kolorem z palety (linia przerywana)
    ax = gca;
    ax.ColorOrderIndex = 4;
    plot(sim_data{1}.tout, sim_data{1}.y_zad, '--', 'LineWidth', 1.5);

    legend_y = [legend_labels, {'$y_{zad}(t)$'}];
    xlabel('$t$, s');
    ylabel('$y(t)$');
    legend(legend_y, 'Location', 'best');
    
    if s_idx == 2
        ylim([-0.5, 2]); % Przycięcie osi w układzie zaburzonym
    end
    zapisz_wykres(fig, sprintf('%s_y.pdf', prefix));

    % Sterowanie u(t)
    fig = figure; hold on; grid on;
    for j = 1:3
        plot(sim_data{j}.tout, sim_data{j}.u, 'LineWidth', 1.5);
    end
    xlabel('$t$, s');
    ylabel('$u(t)$');
    legend(legend_labels, 'Location', 'best');
    
    if s_idx == 2
        ylim([-15, 25]); % Przycięcie osi w układzie zaburzonym
    end
    zapisz_wykres(fig, sprintf('%s_u.pdf', prefix));
end