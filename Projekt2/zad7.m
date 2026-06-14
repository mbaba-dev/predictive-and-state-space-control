function [y_gpc, u_gpc] = zad7(N, Nu, lambda)
    % Domyslne parametry (najlepsze nastawy z zadania 5)
    if nargin < 1 || isempty(N), N = 40; end
    if nargin < 2 || isempty(Nu), Nu = 3; end
    if nargin < 3 || isempty(lambda), lambda = 1.5; end

    % Pobranie danych obiektu 
    evalc('run(''zad3.m'')');

    % Przygotowanie wektorow 
    yzad = [zeros(10, 1); ones(kk-10, 1)];
    t = (0:kk-1) * Tp;

    % Budowa wektorow wielomianow A(z^-1) i B(z^-1)
    A_poly = [1, a1, a2];
    nA = length(A_poly) - 1;

    B_poly = [0, zeros(1, d), b1, b2];
    nB = length(B_poly) - 1;

    % Obliczenie wspolczynnikow odpowiedzi skokowej algorytmem rekurencyjnym
    s = zeros(N, 1);
    for j = 1:N
        sum_b = 0;
        for i = 1:min(j, nB)
            sum_b = sum_b + B_poly(i+1); 
        end
        
        sum_a_s = 0;
        for i = 1:min(j-1, nA)
            sum_a_s = sum_a_s + A_poly(i+1) * s(j-i); 
        end
        
        s(j) = sum_b - sum_a_s;
    end

    % Budowanie macierzy GPC
    M = zeros(N, Nu);
    for col = 1:Nu
        M(col:N, col) = s(1:N-col+1);
    end

    Psi = eye(N);
    Lambda = lambda * eye(Nu);
    K_GPC = inv(M'*Psi*M + Lambda) * M'*Psi;
    K_1 = K_GPC(1, :); 

    % Pętla GPC
    y_gpc = zeros(kk, 1);
    u_gpc = zeros(kk, 1);

    for k = max(nA, nB)+1 : kk
        if (k - 1 - d) > 0, u_past1 = u_gpc(k - 1 - d); else, u_past1 = 0; end
        if (k - 2 - d) > 0, u_past2 = u_gpc(k - 2 - d); else, u_past2 = 0; end
        y_gpc(k) = -a1*y_gpc(k-1) - a2*y_gpc(k-2) + b1*u_past1 + b2*u_past2;

        % Obliczanie odpowiedzi swobodnej (rekurencja)
        y_0 = zeros(N, 1);
        y_model_k = -a1*y_gpc(k-1) - a2*y_gpc(k-2) + b1*u_past1 + b2*u_past2;
        dk = y_gpc(k) - y_model_k; 

        y_pred = zeros(N + nA, 1);
        u_pred = zeros(N + nB, 1);
        
        for i = 1:nA
            y_pred(nA - i + 1) = y_gpc(k - i);
        end
        for i = 1:nB
            u_pred(nB - i + 1) = u_gpc(k - i);
        end

        for p = 1:N
            sum_b_u = 0;
            for i = 1:nB
                idx_u = nB + p - i; 
                if p - i >= 0
                    u_val = u_gpc(k-1); 
                else
                    u_val = u_pred(idx_u);
                end
                sum_b_u = sum_b_u + B_poly(i+1) * u_val;
            end
            
            sum_a_y = 0;
            for i = 1:nA
                idx_y = nA + p - i;
                sum_a_y = sum_a_y + A_poly(i+1) * y_pred(idx_y);
            end
            
            y_0_val = sum_b_u - sum_a_y + dk;
            y_pred(nA + p) = y_0_val;
            y_0(p) = y_0_val;
        end

        % ----- 7.4 -----
        % Prawo regulacji GPC
        Y_zad_vec = ones(N, 1) * yzad(k);
        du = sum(K_1(:) .* (Y_zad_vec - y_0(:)));
        
        u_gpc(k) = u_gpc(k-1) + du;
    end

    % Generuj i eksportuj wykresy jesli uruchomiono jako glowny skrypt
    if nargin == 0 && nargout == 0
        fig1 = figure;
        set(fig1, 'Units', 'centimeters', 'Position', [2, 2, 12, 8]);
        plot(t, yzad, 'k--', 'LineWidth', 1);
        hold on;
        plot(t, y_gpc, 'LineWidth', 1);
        xlabel('$t\ [s]$');
        ylabel('$y(t)$');
        legend("Warto\'s{\'c} zadana", 'GPC', 'Location', 'best');
        grid on;
        set(gca, 'FontSize', 10);
        drawnow;
        ax1 = gca;
        ax1.XTickLabel = strrep(ax1.XTickLabel, '.', ',');
        ax1.YTickLabel = strrep(ax1.YTickLabel, '.', ',');
        exportgraphics(fig1, 'zad7_gpc_wyjscie.pdf', 'ContentType', 'vector');

        fig2 = figure;
        set(fig2, 'Units', 'centimeters', 'Position', [15, 2, 12, 8]);
        stairs(t, u_gpc, 'LineWidth', 1);
        xlabel('$t\ [s]$');
        ylabel('$u(t)$');
        legend('GPC', 'Location', 'best');
        grid on;
        set(gca, 'FontSize', 10);
        drawnow;
        ax2 = gca;
        ax2.XTickLabel = strrep(ax2.XTickLabel, '.', ',');
        ax2.YTickLabel = strrep(ax2.YTickLabel, '.', ',');
        exportgraphics(fig2, 'zad7_gpc_sterowanie.pdf', 'ContentType', 'vector');
    end
end