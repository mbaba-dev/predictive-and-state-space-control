clear all; close all; clc;

% Pobranie danych obiektu i optymalnych nastaw
evalc('run(''zad3.m'')');
N = 40;
Nu = 3;
lambda = 1.5;

% --- DMC ---
D_nom = 80;
s = step(G_z, (0:D_nom-1)*Tp);
M_dmc = zeros(N, Nu);
for col = 1:Nu, M_dmc(col:N, col) = s(1:N-col+1); end
MP = zeros(N, D_nom-1);
for row = 1:N
    for col = 1:D_nom-1
        if row + col < D_nom, MP(row, col) = s(row + col) - s(col);
        else, MP(row, col) = s(D_nom) - s(col); end
    end
end
Psi = eye(N); Lambda = lambda * eye(Nu);
K_DMC = inv(M_dmc'*Psi*M_dmc + Lambda) * M_dmc'*Psi;
Ke_dmc = sum(K_DMC(1, :));
Ku_dmc = K_DMC(1, :) * MP;

% --- GPC ---
A_poly = [1, a1, a2]; nA = length(A_poly) - 1;
B_poly = [zeros(1, d), b1, b2]; nB = length(B_poly) - 1;
s_gpc = zeros(N, 1);
for j = 1:N
    sum_b = 0; for i = 1:min(j, nB), sum_b = sum_b + B_poly(i+1); end
    sum_a_s = 0; for i = 1:min(j-1, nA), sum_a_s = sum_a_s + A_poly(i+1) * s_gpc(j-i); end
    s_gpc(j) = sum_b - sum_a_s;
end
M_gpc = zeros(N, Nu);
for col = 1:Nu, M_gpc(col:N, col) = s_gpc(1:N-col+1); end
K_GPC = inv(M_gpc'*Psi*M_gpc + Lambda) * M_gpc'*Psi;
K_1_gpc = K_GPC(1, :);

% SYMULACJA a) - SKOK WARTOSCI ZADANEJ (bez zaklocen)
kk_a = 200;
yzad_a = [zeros(10, 1); ones(kk_a-10, 1)];
t_a = (0:kk_a-1) * Tp;

% DMC (bez zaklocen)
y_dmc_a = zeros(kk_a, 1); u_dmc_a = zeros(kk_a, 1); Delta_u_past = zeros(D_nom-1, 1);
for k = 3:kk_a
    if (k - 1 - d) > 0, u_past1 = u_dmc_a(k - 1 - d); else, u_past1 = 0; end
    if (k - 2 - d) > 0, u_past2 = u_dmc_a(k - 2 - d); else, u_past2 = 0; end
    y_dmc_a(k) = -a1*y_dmc_a(k-1) - a2*y_dmc_a(k-2) + b1*u_past1 + b2*u_past2;
    du = Ke_dmc * (yzad_a(k) - y_dmc_a(k)) - Ku_dmc * Delta_u_past;
    u_dmc_a(k) = u_dmc_a(k-1) + du;
    for i = D_nom-1:-1:2, Delta_u_past(i) = Delta_u_past(i-1); end
    Delta_u_past(1) = du;
end

% GPC (bez zaklocen)
y_gpc_a = zeros(kk_a, 1); u_gpc_a = zeros(kk_a, 1);
for k = max(nA, nB)+1 : kk_a
    if (k - 1 - d) > 0, u_past1 = u_gpc_a(k - 1 - d); else, u_past1 = 0; end
    if (k - 2 - d) > 0, u_past2 = u_gpc_a(k - 2 - d); else, u_past2 = 0; end
    y_gpc_a(k) = -a1*y_gpc_a(k-1) - a2*y_gpc_a(k-2) + b1*u_past1 + b2*u_past2;
    
    y_0 = zeros(N, 1);
    y_model_k = -a1*y_gpc_a(k-1) - a2*y_gpc_a(k-2) + b1*u_past1 + b2*u_past2;
    dk = y_gpc_a(k) - y_model_k; 
    
    y_pred = zeros(N + nA, 1); u_pred = zeros(N + nB, 1);
    for i = 1:nA, y_pred(nA - i + 1) = y_gpc_a(k - i); end
    for i = 1:nB, u_pred(nB - i + 1) = u_gpc_a(k - i); end
    
    for p = 1:N
        sum_b_u = 0;
        for i = 1:nB
            if p - i >= 0, u_val = u_gpc_a(k-1); else, u_val = u_pred(nB + p - i); end
            sum_b_u = sum_b_u + B_poly(i+1) * u_val;
        end
        sum_a_y = 0;
        for i = 1:nA, sum_a_y = sum_a_y + A_poly(i+1) * y_pred(nA + p - i); end
        y_0_val = sum_b_u - sum_a_y + dk;
        y_pred(nA + p) = y_0_val;
        y_0(p) = y_0_val;
    end
    du = K_1_gpc * (ones(N, 1)*yzad_a(k) - y_0);
    u_gpc_a(k) = u_gpc_a(k-1) + du;
end

% Wykresy (skok wartosci zadanej)
fig_a_y = figure; set(fig_a_y, 'Units', 'centimeters', 'Position', [2, 2, 12, 8]);
plot(t_a, yzad_a, 'k--', 'LineWidth', 1); hold on;
plot(t_a, y_dmc_a, 'LineWidth', 1); plot(t_a, y_gpc_a, 'LineWidth', 1, 'LineStyle', ':'); hold off;
xlabel('$t\ [s]$'); ylabel('$y(t)$');
legend("Warto\'s{\'c} zadana", 'DMC', 'GPC', 'Location', 'best'); grid on; set(gca, 'FontSize', 10); drawnow;
ax = gca; ax.XTickLabel = strrep(ax.XTickLabel, '.', ','); ax.YTickLabel = strrep(ax.YTickLabel, '.', ',');
exportgraphics(fig_a_y, 'zad8a_wyjscie.pdf', 'ContentType', 'vector');

fig_a_u = figure; set(fig_a_u, 'Units', 'centimeters', 'Position', [15, 2, 12, 8]);
stairs(t_a, u_dmc_a, 'LineWidth', 1); hold on; stairs(t_a, u_gpc_a, 'LineWidth', 1, 'LineStyle', ':'); hold off;
xlabel('$t\ [s]$'); ylabel('$u(t)$');
legend('DMC', 'GPC', 'Location', 'best'); grid on; set(gca, 'FontSize', 10); drawnow;
ax = gca; ax.XTickLabel = strrep(ax.XTickLabel, '.', ','); ax.YTickLabel = strrep(ax.YTickLabel, '.', ',');
exportgraphics(fig_a_u, 'zad8a_sterowanie.pdf', 'ContentType', 'vector');


% SYMULACJA b) - SKOK ZAKLOCENIA (przy stalej wartosci zadanej yzad=1)
kk_b = 300; 
yzad_b = [zeros(10, 1); ones(kk_b-10, 1)];
t_b = (0:kk_b-1) * Tp;
k_zaklocenie = 150; % Krok, w ktorym uderza zaklocenie 
z_val = 0.5;        % Wartosc zaklocenia do wyjscia

% DMC (z zakloceniem)
y_dmc_b = zeros(kk_b, 1); u_dmc_b = zeros(kk_b, 1); Delta_u_past = zeros(D_nom-1, 1);
for k = 3:kk_b
    if (k - 1 - d) > 0, u_past1 = u_dmc_b(k - 1 - d); else, u_past1 = 0; end
    if (k - 2 - d) > 0, u_past2 = u_dmc_b(k - 2 - d); else, u_past2 = 0; end
    y_dmc_b(k) = -a1*y_dmc_b(k-1) - a2*y_dmc_b(k-2) + b1*u_past1 + b2*u_past2;
    
    % --- DODANIE ZAKLOCENIA NIEMIERZALNEGO ---
    if k >= k_zaklocenie, y_dmc_b(k) = y_dmc_b(k) + z_val; end
    
    du = Ke_dmc * (yzad_b(k) - y_dmc_b(k)) - Ku_dmc * Delta_u_past;
    u_dmc_b(k) = u_dmc_b(k-1) + du;
    for i = D_nom-1:-1:2, Delta_u_past(i) = Delta_u_past(i-1); end
    Delta_u_past(1) = du;
end

% GPC (z zakloceniem)
y_gpc_b = zeros(kk_b, 1); u_gpc_b = zeros(kk_b, 1);
for k = max(nA, nB)+1 : kk_b
    if (k - 1 - d) > 0, u_past1 = u_gpc_b(k - 1 - d); else, u_past1 = 0; end
    if (k - 2 - d) > 0, u_past2 = u_gpc_b(k - 2 - d); else, u_past2 = 0; end
    y_gpc_b(k) = -a1*y_gpc_b(k-1) - a2*y_gpc_b(k-2) + b1*u_past1 + b2*u_past2;
    
    % --- DODANIE ZAKLOCENIA NIEMIERZALNEGO ---
    if k >= k_zaklocenie, y_gpc_b(k) = y_gpc_b(k) + z_val; end
    
    y_0 = zeros(N, 1);
    y_model_k = -a1*y_gpc_b(k-1) - a2*y_gpc_b(k-2) + b1*u_past1 + b2*u_past2;
    dk = y_gpc_b(k) - y_model_k;
    
    y_pred = zeros(N + nA, 1); u_pred = zeros(N + nB, 1);
    for i = 1:nA, y_pred(nA - i + 1) = y_gpc_b(k - i); end
    for i = 1:nB, u_pred(nB - i + 1) = u_gpc_b(k - i); end
    
    for p = 1:N
        sum_b_u = 0;
        for i = 1:nB
            if p - i >= 0, u_val = u_gpc_b(k-1); else, u_val = u_pred(nB + p - i); end
            sum_b_u = sum_b_u + B_poly(i+1) * u_val;
        end
        sum_a_y = 0;
        for i = 1:nA, sum_a_y = sum_a_y + A_poly(i+1) * y_pred(nA + p - i); end
        y_0_val = sum_b_u - sum_a_y + dk;
        y_pred(nA + p) = y_0_val;
        y_0(p) = y_0_val;
    end
    du = K_1_gpc * (ones(N, 1)*yzad_b(k) - y_0);
    u_gpc_b(k) = u_gpc_b(k-1) + du;
end

% Wykresy (zaklocenie)
fig_b_y = figure; set(fig_b_y, 'Units', 'centimeters', 'Position', [2, 2, 12, 8]);
plot(t_b, yzad_b, 'k--', 'LineWidth', 1); hold on;
plot(t_b, y_dmc_b, 'LineWidth', 1); plot(t_b, y_gpc_b, 'LineWidth', 1, 'LineStyle', ':'); hold off;
xlabel('$t\ [s]$'); ylabel('$y(t)$');
legend("Warto\'s{\'c} zadana", 'DMC', 'GPC', 'Location', 'best'); grid on; set(gca, 'FontSize', 10); drawnow;
ax = gca; ax.XTickLabel = strrep(ax.XTickLabel, '.', ','); ax.YTickLabel = strrep(ax.YTickLabel, '.', ',');
exportgraphics(fig_b_y, 'zad8b_zaklocenie_wyjscie.pdf', 'ContentType', 'vector');

fig_b_u = figure; set(fig_b_u, 'Units', 'centimeters', 'Position', [15, 2, 12, 8]);
stairs(t_b, u_dmc_b, 'LineWidth', 1); hold on; stairs(t_b, u_gpc_b, 'LineWidth', 1, 'LineStyle', ':'); hold off;
xlabel('$t\ [s]$'); ylabel('$u(t)$');
legend('DMC', 'GPC', 'Location', 'best'); grid on; set(gca, 'FontSize', 10); drawnow;
ax = gca; ax.XTickLabel = strrep(ax.XTickLabel, '.', ','); ax.YTickLabel = strrep(ax.YTickLabel, '.', ',');
exportgraphics(fig_b_u, 'zad8b_zaklocenie_sterowanie.pdf', 'ContentType', 'vector');