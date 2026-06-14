function [y_dmc, u_dmc, y_pid, u_pid] = zad4(N, Nu, lambda)
    if nargin < 1 || isempty(N), N = 80; end
    if nargin < 2 || isempty(Nu), Nu = 10; end
    if nargin < 3 || isempty(lambda), lambda = 1; end

    evalc('run(''zad3.m'')');

    D = 80; 

    yzad = [zeros(10, 1); ones(kk-10, 1)];
    t = (0:kk-1) * Tp;

    s = step(G_z, (0:D-1)*Tp);

    M = zeros(N, Nu);
    for col = 1:Nu
        M(col:N, col) = s(1:N-col+1);
    end

    MP = zeros(N, D-1);
    for row = 1:N
        for col = 1:D-1
            if row + col < D
                MP(row, col) = s(row + col) - s(col);
            else
                MP(row, col) = s(D) - s(col);
            end
        end
    end

    Psi = eye(N);
    Lambda = lambda * eye(Nu);
    K_DMC = inv(M'*Psi*M + Lambda) * M'*Psi;
    Ke = sum(K_DMC(1, :));
    Ku = K_DMC(1, :) * MP;

    % ----- 4.2 -----
    % Pętla PID
    y_pid = zeros(kk, 1);
    u_pid = zeros(kk, 1);
    e_pid = zeros(kk, 1);

    for k = 3:kk
        if (k - 1 - d) > 0, u_past1 = u_pid(k - 1 - d); else, u_past1 = 0; end
        if (k - 2 - d) > 0, u_past2 = u_pid(k - 2 - d); else, u_past2 = 0; end
        y_pid(k) = -a1*y_pid(k-1) - a2*y_pid(k-2) + b1*u_past1 + b2*u_past2;
        
        e_pid(k) = yzad(k) - y_pid(k);
        u_pid(k) = r0*e_pid(k) + r1*e_pid(k-1) + r2*e_pid(k-2) + u_pid(k-1);
    end

    % ----- 4.3 -----
    % Pętla DMC
    y_dmc = zeros(kk, 1);
    u_dmc = zeros(kk, 1);
    Delta_u_past = zeros(D-1, 1);

    for k = 3:kk
        if (k - 1 - d) > 0, u_past1 = u_dmc(k - 1 - d); else, u_past1 = 0; end
        if (k - 2 - d) > 0, u_past2 = u_dmc(k - 2 - d); else, u_past2 = 0; end
        y_dmc(k) = -a1*y_dmc(k-1) - a2*y_dmc(k-2) + b1*u_past1 + b2*u_past2;
        
        du = Ke * (yzad(k) - y_dmc(k)) - Ku * Delta_u_past;
        u_dmc(k) = u_dmc(k-1) + du;
        
        for i = D-1:-1:2
            Delta_u_past(i) = Delta_u_past(i-1);
        end
        Delta_u_past(1) = du;
    end

    % Generuj i eksportuj wykresy tylko przy wywolaniu bez argumentow wyjsciowych i wejsciowych
    if nargin == 0 && nargout == 0
        fig1 = figure;
        set(fig1, 'Units', 'centimeters', 'Position', [2, 2, 12, 8]);
        plot(t, yzad, 'k--', 'LineWidth', 1);
        hold on;
        plot(t, y_pid, 'LineWidth', 1);
        plot(t, y_dmc, 'LineWidth', 1);
        xlabel('$t\ [s]$');
        ylabel('$y(t)$');
        legend("Warto\'s{\'c} zadana", 'PID', 'DMC', 'Location', 'best');
        grid on;
        set(gca, 'FontSize', 10);
        drawnow;
        ax1 = gca;
        ax1.XTickLabel = strrep(ax1.XTickLabel, '.', ',');
        ax1.YTickLabel = strrep(ax1.YTickLabel, '.', ',');
        exportgraphics(fig1, 'zad4_wyjscie.pdf', 'ContentType', 'vector');

        fig2 = figure;
        set(fig2, 'Units', 'centimeters', 'Position', [15, 2, 12, 8]);
        stairs(t, u_pid, 'LineWidth', 1);
        hold on;
        stairs(t, u_dmc, 'LineWidth', 1);
        xlabel('$t\ [s]$');
        ylabel('$u(t)$');
        legend('PID', 'DMC', 'Location', 'best');
        grid on;
        set(gca, 'FontSize', 10);
        drawnow;
        ax2 = gca;
        ax2.XTickLabel = strrep(ax2.XTickLabel, '.', ',');
        ax2.YTickLabel = strrep(ax2.YTickLabel, '.', ',');
        exportgraphics(fig2, 'zad4_sterowanie.pdf', 'ContentType', 'vector');
    end
end