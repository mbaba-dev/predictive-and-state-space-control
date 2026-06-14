clear all; close all; clc;

% Pobranie nominalnych nastaw i danych obiektu
evalc('run(''zad3.m'')');
N_opt = 40;
Nu_opt = 3;
lambda_opt = 1.5;

% 1. PRZYGOTOWANIE NOMINALNYCH MACIERZY DLA DMC I GPC
% --- DMC ---
D_nom = 80;
s_nom = step(G_z, (0:D_nom-1)*Tp);
M_dmc = zeros(N_opt, Nu_opt);
for col = 1:Nu_opt, M_dmc(col:N_opt, col) = s_nom(1:N_opt-col+1); end
MP = zeros(N_opt, D_nom-1);
for row = 1:N_opt
    for col = 1:D_nom-1
        if row + col < D_nom, MP(row, col) = s_nom(row + col) - s_nom(col);
        else, MP(row, col) = s_nom(D_nom) - s_nom(col); end
    end
end
Psi = eye(N_opt); Lambda = lambda_opt * eye(Nu_opt);
K_DMC = inv(M_dmc'*Psi*M_dmc + Lambda) * M_dmc'*Psi;
Ke_dmc = sum(K_DMC(1, :));
Ku_dmc = K_DMC(1, :) * MP;

% --- GPC ---
A_poly = [1, a1, a2]; nA = length(A_poly) - 1;
B_poly = [0, zeros(1, d), b1, b2]; nB = length(B_poly) - 1;
s_gpc = zeros(N_opt, 1);
for j = 1:N_opt
    sum_b = 0; for i = 1:min(j, nB), sum_b = sum_b + B_poly(i+1); end
    sum_a_s = 0; for i = 1:min(j-1, nA), sum_a_s = sum_a_s + A_poly(i+1) * s_gpc(j-i); end
    s_gpc(j) = sum_b - sum_a_s;
end
M_gpc = zeros(N_opt, Nu_opt);
for col = 1:Nu_opt, M_gpc(col:N_opt, col) = s_gpc(1:N_opt-col+1); end
K_GPC = inv(M_gpc'*Psi*M_gpc + Lambda) * M_gpc'*Psi;
K_1_gpc = K_GPC(1, :);


% Parametry badania stabilnosci
To_ratio = 1.0:0.1:2.0;
K_ratio_pid = zeros(length(To_ratio), 1);
K_ratio_dmc = zeros(length(To_ratio), 1);
K_ratio_gpc = zeros(length(To_ratio), 1);

kk_stab = 400;
yzad_stab = [zeros(10, 1); ones(kk_stab-10, 1)];

% Model projektowy (staly)
num_s_nom = K0;
den_s_nom = [T1*T2, T1+T2, 1];

for t_idx = 1:length(To_ratio)
    current_To = T0 * To_ratio(t_idx);
    current_d = round(current_To / Tp);
    
    % Wyznaczanie granic dla PID, DMC i GPC
    K_ratio_pid(t_idx) = znajdz_granice_stabilnosci_pid(r0, r1, r2, den_s_nom, num_s_nom, current_To, current_d, Tp, kk_stab, yzad_stab, K0);
    K_ratio_dmc(t_idx) = znajdz_granice_stabilnosci_dmc(Ke_dmc, Ku_dmc, D_nom, den_s_nom, num_s_nom, current_To, current_d, Tp, kk_stab, yzad_stab, K0);
    K_ratio_gpc(t_idx) = znajdz_granice_stabilnosci_gpc(K_1_gpc, A_poly, B_poly, nA, nB, N_opt, den_s_nom, num_s_nom, current_To, current_d, Tp, kk_stab, yzad_stab, K0);
end

% Wykres obszarow stabilnosci dla trzech algorytmow
fig_stab = figure;
set(fig_stab, 'Units', 'centimeters', 'Position', [2, 2, 14, 10]);
plot(To_ratio, K_ratio_pid, '-o', 'LineWidth', 1.5);
hold on;
plot(To_ratio, K_ratio_dmc, '-s', 'LineWidth', 1.5);
plot(To_ratio, K_ratio_gpc, '-^', 'LineWidth', 1.5);
hold off;
xlabel('$T_0 / T_0^{nom}$');
ylabel('$K_o / K_o^{nom}$');
legend('PID', 'DMC', 'GPC', 'Location', 'best');
grid on;
set(gca, 'FontSize', 11);
drawnow;
ax = gca;
ax.XTickLabel = strrep(ax.XTickLabel, '.', ',');
ax.YTickLabel = strrep(ax.YTickLabel, '.', ',');
exportgraphics(fig_stab, 'zad9_obszary_stabilnosci.pdf', 'ContentType', 'vector');


% =========================================================================
% FUNKCJE POMOCNICZE
% =========================================================================

function K_lim = znajdz_granice_stabilnosci_pid(r0, r1, r2, den_s, num_s, To, d_real, Tp, kk, yzad, K0_nom)
    K_min = 0.01; K_max = 10.0; tol = 1e-3;
    while (K_max - K_min) > tol
        K_mid = (K_min + K_max) / 2;
        G_s_real = tf(num_s * K_mid, den_s, 'InputDelay', To);
        G_z_real = c2d(G_s_real, Tp, 'zoh');
        [num_r, den_r] = tfdata(G_z_real, 'v');
        ar1 = den_r(2); ar2 = den_r(3); br1 = num_r(2); br2 = num_r(3);
        
        y = zeros(kk, 1); u = zeros(kk, 1); e = zeros(kk, 1); stabilny = true;
        for k = 3:kk
            if (k - 1 - d_real) > 0, u_past1 = u(k - 1 - d_real); else, u_past1 = 0; end
            if (k - 2 - d_real) > 0, u_past2 = u(k - 2 - d_real); else, u_past2 = 0; end
            y(k) = -ar1*y(k-1) - ar2*y(k-2) + br1*u_past1 + br2*u_past2;
            e(k) = yzad(k) - y(k);
            u(k) = r0*e(k) + r1*e(k-1) + r2*e(k-2) + u(k-1);
            if abs(y(k)) > 1e4 || isnan(y(k)), stabilny = false; break; end
        end
        if stabilny, K_min = K_mid; else, K_max = K_mid; end
    end
    K_lim = (K_mid * K0_nom) / K0_nom;
end

function K_lim = znajdz_granice_stabilnosci_dmc(Ke, Ku, D, den_s, num_s, To, d_real, Tp, kk, yzad, K0_nom)
    K_min = 0.01; K_max = 10.0; tol = 1e-3;
    while (K_max - K_min) > tol
        K_mid = (K_min + K_max) / 2;
        G_s_real = tf(num_s * K_mid, den_s, 'InputDelay', To);
        G_z_real = c2d(G_s_real, Tp, 'zoh');
        [num_r, den_r] = tfdata(G_z_real, 'v');
        ar1 = den_r(2); ar2 = den_r(3); br1 = num_r(2); br2 = num_r(3);
        
        y = zeros(kk, 1); u = zeros(kk, 1); Delta_u_past = zeros(D-1, 1); stabilny = true;
        for k = 3:kk
            if (k - 1 - d_real) > 0, u_past1 = u(k - 1 - d_real); else, u_past1 = 0; end
            if (k - 2 - d_real) > 0, u_past2 = u(k - 2 - d_real); else, u_past2 = 0; end
            y(k) = -ar1*y(k-1) - ar2*y(k-2) + br1*u_past1 + br2*u_past2;
            
            du = Ke * (yzad(k) - y(k)) - Ku * Delta_u_past;
            u(k) = u(k-1) + du;
            for i = D-1:-1:2, Delta_u_past(i) = Delta_u_past(i-1); end
            Delta_u_past(1) = du;
            if abs(y(k)) > 1e4 || isnan(y(k)), stabilny = false; break; end
        end
        if stabilny, K_min = K_mid; else, K_max = K_mid; end
    end
    K_lim = (K_mid * K0_nom) / K0_nom;
end

function K_lim = znajdz_granice_stabilnosci_gpc(K_1_gpc, A_poly, B_poly, nA, nB, N, den_s, num_s, To, d_real, Tp, kk, yzad, K0_nom)
    K_min = 0.01; K_max = 10.0; tol = 1e-3;
    
    while (K_max - K_min) > tol
        K_mid = (K_min + K_max) / 2;
        G_s_real = tf(num_s * K_mid, den_s, 'InputDelay', To);
        G_z_real = c2d(G_s_real, Tp, 'zoh');
        [num_r, den_r] = tfdata(G_z_real, 'v');
        ar1 = den_r(2); ar2 = den_r(3); br1 = num_r(2); br2 = num_r(3);
        
        y = zeros(kk, 1); u = zeros(kk, 1); stabilny = true;
        for k = max(nA, nB)+1 : kk
            if (k - 1 - d_real) > 0, u_past1 = u(k - 1 - d_real); else, u_past1 = 0; end
            if (k - 2 - d_real) > 0, u_past2 = u(k - 2 - d_real); else, u_past2 = 0; end
            y(k) = -ar1*y(k-1) - ar2*y(k-2) + br1*u_past1 + br2*u_past2;
            
            % Nominalna predykcja wyjscia modelu
            y_model_k = -A_poly(2)*y(k-1) - A_poly(3)*y(k-2);
            for i = 1:nB
                if (k-i) > 0, u_val_nom = u(k-i); else, u_val_nom = 0; end
                y_model_k = y_model_k + B_poly(i+1) * u_val_nom;
            end
            
            dk = y(k) - y_model_k; 
            
            y_pred = zeros(N + nA, 1); u_pred = zeros(N + nB, 1);
            for i = 1:nA, y_pred(nA - i + 1) = y(k - i); end
            for i = 1:nB, u_pred(nB - i + 1) = u(k - i); end
            
            for p = 1:N
                sum_b_u = 0;
                for i = 1:nB
                    if p - i >= 0, u_val = u(k-1); else, u_val = u_pred(nB + p - i); end
                    sum_b_u = sum_b_u + B_poly(i+1) * u_val;
                end
                sum_a_y = 0;
                for i = 1:nA, sum_a_y = sum_a_y + A_poly(i+1) * y_pred(nA + p - i); end
                y_0_val = sum_b_u - sum_a_y + dk;
                y_pred(nA + p) = y_0_val;
                y_0(p) = y_0_val;
            end
            
            du = sum(K_1_gpc(:) .* (ones(N, 1)*yzad(k) - y_0(:)));
            u(k) = u(k-1) + du;
            if abs(y(k)) > 1e4 || isnan(y(k)), stabilny = false; break; end
        end
        if stabilny, K_min = K_mid; else, K_max = K_mid; end
    end
    K_lim = (K_mid * K0_nom) / K0_nom;
end