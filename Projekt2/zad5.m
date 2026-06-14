clear all; close all; clc;

evalc('run(''zad3.m'')');

yzad = [zeros(10, 1); ones(kk-10, 1)];
t = (0:kk-1) * Tp;

% Punkt 5a): Nominalna symulacja DMC N=80, Nu=80, lambda=1
[y_a, u_a] = zad4(80, 80, 1);

% Punkt 5b): Wpływ horyzontu predykcji N (przy Nu = N, lambda = 1)
[y_b20, u_b20] = zad4(20, 20, 1);
[y_b40, u_b40] = zad4(40, 40, 1);
[y_b80, u_b80] = zad4(80, 80, 1);

% Eksport wykresów dla punktu 5b (wyjscia)
fig_b_y = figure;
set(fig_b_y, 'Units', 'centimeters', 'Position', [2, 2, 12, 8]);
plot(t, yzad, 'k--', 'LineWidth', 1);
hold on;
plot(t, y_b20, 'LineWidth', 1);
plot(t, y_b40, 'LineWidth', 1);
plot(t, y_b80, 'LineWidth', 1);
hold off;
xlabel('$t\ [s]$');
ylabel('$y(t)$');
legend("Warto\'s{\'c} zadana", '$N=20$', '$N=40$', '$N=80$', 'Location', 'best');
grid on;
set(gca, 'FontSize', 10);
drawnow;
ax = gca;
ax.XTickLabel = strrep(ax.XTickLabel, '.', ',');
ax.YTickLabel = strrep(ax.YTickLabel, '.', ',');
exportgraphics(fig_b_y, 'zad5b_wyjscie.pdf', 'ContentType', 'vector');

% Eksport wykresów dla punktu 5b (sterowania)
fig_b_u = figure;
set(fig_b_u, 'Units', 'centimeters', 'Position', [15, 2, 12, 8]);
stairs(t, u_b20, 'LineWidth', 1);
hold on;
stairs(t, u_b40, 'LineWidth', 1);
stairs(t, u_b80, 'LineWidth', 1);
hold off;
xlabel('$t\ [s]$');
ylabel('$u(t)$');
legend('$N=20$', '$N=40$', '$N=80$', 'Location', 'best');
grid on;
set(gca, 'FontSize', 10);
drawnow;
ax = gca;
ax.XTickLabel = strrep(ax.XTickLabel, '.', ',');
ax.YTickLabel = strrep(ax.YTickLabel, '.', ',');
exportgraphics(fig_b_u, 'zad5b_sterowanie.pdf', 'ContentType', 'vector');

% Punkt 5c): Badanie wpływ horyzontu sterowania Nu z punktem odniesienia Nu = 40 (przy N = 40, lambda = 1)
[y_c1, u_c1] = zad4(40, 1, 1);
[y_c2, u_c2] = zad4(40, 2, 1);
[y_c3, u_c3] = zad4(40, 3, 1);
[y_c5, u_c5] = zad4(40, 5, 1);
[y_c40, u_c40] = zad4(40, 40, 1);

% Eksport wykresów dla punktu 5c (wyjscia)
fig_c_y = figure;
set(fig_c_y, 'Units', 'centimeters', 'Position', [2, 2, 12, 8]);
plot(t, yzad, 'k--', 'LineWidth', 1);
hold on;
plot(t, y_c1, 'LineWidth', 1);
plot(t, y_c2, 'LineWidth', 1);
plot(t, y_c3, 'LineWidth', 1);
plot(t, y_c5, 'LineWidth', 1);
plot(t, y_c40, 'LineWidth', 1);
hold off;
xlabel('$t\ [s]$');
ylabel('$y(t)$');
legend("Warto\'s{\'c} zadana", '$N_u=1$', '$N_u=2$', '$N_u=3$', '$N_u=5$', '$N_u=40$', 'Location', 'best');
grid on;
set(gca, 'FontSize', 10);
drawnow;
ax = gca;
ax.XTickLabel = strrep(ax.XTickLabel, '.', ',');
ax.YTickLabel = strrep(ax.YTickLabel, '.', ',');
exportgraphics(fig_c_y, 'zad5c_wyjscie.pdf', 'ContentType', 'vector');

% Eksport wykresów dla punktu 5c (sterowania)
fig_c_u = figure;
set(fig_c_u, 'Units', 'centimeters', 'Position', [15, 2, 12, 8]);
stairs(t, u_c1, 'LineWidth', 1);
hold on;
stairs(t, u_c2, 'LineWidth', 1);
stairs(t, u_c3, 'LineWidth', 1);
stairs(t, u_c5, 'LineWidth', 1);
stairs(t, u_c40, 'LineWidth', 1);
hold off;
xlabel('$t\ [s]$');
ylabel('$u(t)$');
legend('$N_u=1$', '$N_u=2$', '$N_u=3$', '$N_u=5$', '$N_u=40$', 'Location', 'best');
grid on;
set(gca, 'FontSize', 10);
drawnow;
ax = gca;
ax.XTickLabel = strrep(ax.XTickLabel, '.', ',');
ax.YTickLabel = strrep(ax.YTickLabel, '.', ',');
exportgraphics(fig_c_u, 'zad5c_sterowanie.pdf', 'ContentType', 'vector');

% Punkt 5d): Dokładniejsze badanie wpływ kary lambda w wybranym przedziale kompromisowym (przy N = 40, Nu = 3)
[y_d05, u_d05] = zad4(40, 3, 0.5);
[y_d15, u_d15] = zad4(40, 3, 1.5);
[y_d30, u_d30] = zad4(40, 3, 3);
[y_d50, u_d50] = zad4(40, 3, 5);

% Eksport wykresów dla punktu 5d (wyjscia)
fig_d_y = figure;
set(fig_d_y, 'Units', 'centimeters', 'Position', [2, 2, 12, 8]);
plot(t, yzad, 'k--', 'LineWidth', 1);
hold on;
plot(t, y_d05, 'LineWidth', 1);
plot(t, y_d15, 'LineWidth', 1);
plot(t, y_d30, 'LineWidth', 1);
plot(t, y_d50, 'LineWidth', 1);
hold off;
xlabel('$t\ [s]$');
ylabel('$y(t)$');
legend("Warto\'s{\'c} zadana", '$\lambda=0{,}5$', '$\lambda=1{,}5$', '$\lambda=3$', '$\lambda=5$', 'Location', 'best');
grid on;
set(gca, 'FontSize', 10);
drawnow;
ax = gca;
ax.XTickLabel = strrep(ax.XTickLabel, '.', ',');
ax.YTickLabel = strrep(ax.YTickLabel, '.', ',');
exportgraphics(fig_d_y, 'zad5d_wyjscie.pdf', 'ContentType', 'vector');

% Eksport wykresów dla punktu 5d (sterowania)
fig_d_u = figure;
set(fig_d_u, 'Units', 'centimeters', 'Position', [15, 2, 12, 8]);
stairs(t, u_d05, 'LineWidth', 1);
hold on;
stairs(t, u_d15, 'LineWidth', 1);
stairs(t, u_d30, 'LineWidth', 1);
stairs(t, u_d50, 'LineWidth', 1);
hold off;
xlabel('$t\ [s]$');
ylabel('$u(t)$');
legend('$\lambda=0{,}5$', '$\lambda=1{,}5$', '$\lambda=3$', '$\lambda=5$', 'Location', 'best');
grid on;
set(gca, 'FontSize', 10);
drawnow;
ax = gca;
ax.XTickLabel = strrep(ax.XTickLabel, '.', ',');
ax.YTickLabel = strrep(ax.YTickLabel, '.', ',');
exportgraphics(fig_d_u, 'zad5d_sterowanie.pdf', 'ContentType', 'vector');