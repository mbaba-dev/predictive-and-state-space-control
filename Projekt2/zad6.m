clear all; close all; clc;

evalc('run(''zad3.m'')');

% Optymalne parametry DMC wybrane w zadaniu 5
D_nom = 80;
N_opt = 40;
Nu_opt = 3;
lambda_opt = 1.5;

s_opt = step(G_z, (0:D_nom-1)*Tp);

% Nominalna symulacja porównawcza PID i DMC
kk_comp = 200;
yzad_comp = [zeros(10, 1); ones(kk-10, 1)];
t_comp = (0:kk_comp-1) * Tp;

% Symulacja nominalnego PID
y_pid = zeros(kk_comp, 1);
u_pid = zeros(kk_comp, 1);
e_pid = zeros(kk_comp, 1);
for k = 3:kk_comp
    if (k - 1 - d) > 0, u_past1 = u_pid(k - 1 - d); else, u_past1 = 0; end
    if (k - 2 - d) > 0, u_past2 = u_pid(k - 2 - d); else, u_past2 = 0; end
    y_pid(k) = -a1*y_pid(k-1) - a2*y_pid(k-2) + b1*u_past1 + b2*u_past2;
    e_pid(k) = yzad_comp(k) - y_pid(k);
    u_pid(k) = r0*e_pid(k) + r1*e_pid(k-1) + r2*e_pid(k-2) + u_pid(k-1);
end

% Symulacja nominalnego DMC
[y_dmc, u_dmc] = zad4(N_opt, Nu_opt, lambda_opt);

% Wykres wyjscia y(t)
fig_comp_y = figure;
set(fig_comp_y, 'Units', 'centimeters', 'Position', [2, 2, 12, 8]);
plot(t_comp, yzad_comp, 'k--', 'LineWidth', 1);
hold on;
plot(t_comp, y_pid, 'LineWidth', 1);
plot(t_comp, y_dmc, 'LineWidth', 1);
hold off;
xlabel('$t\ [s]$');
ylabel('$y(t)$');
legend("Warto\'s{\'c} zadana", 'PID', 'DMC', 'Location', 'best');
grid on;
set(gca, 'FontSize', 10);
drawnow;
ax = gca;
ax.XTickLabel = strrep(ax.XTickLabel, '.', ',');
ax.YTickLabel = strrep(ax.YTickLabel, '.', ',');
exportgraphics(fig_comp_y, 'zad6_porownanie_wyjscie.pdf', 'ContentType', 'vector');

% Wykres sterowania u(t)
fig_comp_u = figure;
set(fig_comp_u, 'Units', 'centimeters', 'Position', [15, 2, 12, 8]);
stairs(t_comp, u_pid, 'LineWidth', 1);
hold on;
stairs(t_comp, u_dmc, 'LineWidth', 1);
hold off;
xlabel('$t\ [s]$');
ylabel('$u(t)$');
legend('PID', 'DMC', 'Location', 'best');
grid on;
set(gca, 'FontSize', 10);
drawnow;
ax = gca;
ax.XTickLabel = strrep(ax.XTickLabel, '.', ',');
ax.YTickLabel = strrep(ax.YTickLabel, '.', ',');
exportgraphics(fig_comp_u, 'zad6_porownanie_sterowanie.pdf', 'ContentType', 'vector');

% Badanie obszaru stabilnosci
To_ratio = 1.0:0.1:2.0;
K_ratio_pid = zeros(length(To_ratio), 1);
K_ratio_dmc = zeros(length(To_ratio), 1);

kk_stab = 400;
yzad_stab = [zeros(10, 1); ones(kk_stab-10, 1)];

% Model projektowy uzywany przez DMC 
num_s_nom = K0;
den_s_nom = [T1*T2, T1+T2, 1];

for t_idx = 1:length(To_ratio)
    current_To = T0 * To_ratio(t_idx);
    current_d = round(current_To / Tp);
    
    % Wyznaczanie granicy stabilnosci dla PID
    K_ratio_pid(t_idx) = znajdz_granice_stabilnosci_pid(r0, r1, r2, den_s_nom, num_s_nom, current_To, current_d, Tp, kk_stab, yzad_stab, K0);
    
    % Wyznaczanie granicy stabilnosci dla DMC
    K_ratio_dmc(t_idx) = znajdz_granice_stabilnosci_dmc(s_opt, D_nom, N_opt, Nu_opt, lambda_opt, den_s_nom, num_s_nom, current_To, current_d, Tp, kk_stab, yzad_stab, K0);
end

% Wykres obszarow stabilnosci
fig_stab = figure;
set(fig_stab, 'Units', 'centimeters', 'Position', [2, 2, 12, 8]);
plot(To_ratio, K_ratio_pid, '-o', 'LineWidth', 1);
hold on;
plot(To_ratio, K_ratio_dmc, '-s', 'LineWidth', 1);
hold off;
xlabel('$T_0 / T_0^{nom}$');
ylabel('$K_o / K_o^{nom}$');
legend('PID', 'DMC', 'Location', 'best');
grid on;
set(gca, 'FontSize', 10);
drawnow;
ax = gca;
ax.XTickLabel = strrep(ax.XTickLabel, '.', ',');
ax.YTickLabel = strrep(ax.YTickLabel, '.', ',');
exportgraphics(fig_stab, 'zad6_obszary_stabilnosci.pdf', 'ContentType', 'vector');


function K_lim = znajdz_granice_stabilnosci_pid(r0, r1, r2, den_s, num_s, To, d_real, Tp, kk, yzad, K0_nom)
    K_min = 0.01;
    K_max = 10.0;
    tol = 1e-4;
    
    while (K_max - K_min) > tol
        K_mid = (K_min + K_max) / 2;
        G_s_real = tf(num_s * K_mid, den_s, 'InputDelay', To);
        G_z_real = c2d(G_s_real, Tp, 'zoh');
        [num_r, den_r] = tfdata(G_z_real, 'v');
        
        ar1 = den_r(2); ar2 = den_r(3);
        br1 = num_r(2); br2 = num_r(3);
        
        y = zeros(kk, 1);
        u = zeros(kk, 1);
        e = zeros(kk, 1);
        stabilny = true;
        
        for k = 3:kk
            if (k - 1 - d_real) > 0, u_past1 = u(k - 1 - d_real); else, u_past1 = 0; end
            if (k - 2 - d_real) > 0, u_past2 = u(k - 2 - d_real); else, u_past2 = 0; end
            y(k) = -ar1*y(k-1) - ar2*y(k-2) + br1*u_past1 + br2*u_past2;
            
            e(k) = yzad(k) - y(k);
            u(k) = r0*e(k) + r1*e(k-1) + r2*e(k-2) + u(k-1);
            
            if abs(y(k)) > 1e4 || isnan(y(k))
                stabilny = false;
                break;
            end
        end
        
        if stabilny
            K_min = K_mid;
        else
            K_max = K_mid;
        end
    end
    K_lim = (K_mid * K0_nom) / K0_nom;
end

function K_lim = znajdz_granice_stabilnosci_dmc(s, D, N, Nu, lambda, den_s, num_s, To, d_real, Tp, kk, yzad, K0_nom)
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

    K_min = 0.01;
    K_max = 10.0;
    tol = 1e-4;
    
    while (K_max - K_min) > tol
        K_mid = (K_min + K_max) / 2;
        G_s_real = tf(num_s * K_mid, den_s, 'InputDelay', To);
        G_z_real = c2d(G_s_real, Tp, 'zoh');
        [num_r, den_r] = tfdata(G_z_real, 'v');
        
        ar1 = den_r(2); ar2 = den_r(3);
        br1 = num_r(2); br2 = num_r(3);
        
        y = zeros(kk, 1);
        u = zeros(kk, 1);
        Delta_u_past = zeros(D-1, 1);
        stabilny = true;
        
        for k = 3:kk
            if (k - 1 - d_real) > 0, u_past1 = u(k - 1 - d_real); else, u_past1 = 0; end
            if (k - 2 - d_real) > 0, u_past2 = u(k - 2 - d_real); else, u_past2 = 0; end
            y(k) = -ar1*y(k-1) - ar2*y(k-2) + br1*u_past1 + br2*u_past2;
            
            du = Ke * (yzad(k) - y(k)) - Ku * Delta_u_past;
            u(k) = u(k-1) + du;
            
            for i = D-1:-1:2
                Delta_u_past(i) = Delta_u_past(i-1);
            end
            Delta_u_past(1) = du;
            
            if abs(y(k)) > 1e4 || isnan(y(k))
                stabilny = false;
                break;
            end
        end
        
        if stabilny
            K_min = K_mid;
        else
            K_max = K_mid;
        end
    end
    K_lim = (K_mid * K0_nom) / K0_nom;
end