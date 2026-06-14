close all;

K0 = 3.6;
T0 = 5;
T1 = 1.84;
T2 = 5.5;
Tp = 0.5;
d = T0 / Tp;

num_s = K0;
den_s = [T1*T2, T1+T2, 1];
G_s = tf(num_s, den_s, 'InputDelay', T0);

G_z = c2d(G_s, Tp, 'zoh');

K_stat_s = dcgain(G_s);
K_stat_z = dcgain(G_z);

disp(['Wzmocnienie statyczne G(s): ', num2str(K_stat_s)]);
disp(['Wzmocnienie statyczne G(z): ', num2str(K_stat_z)]);

set(0, 'defaulttextinterpreter', 'latex');
set(0, 'defaultLegendInterpreter', 'latex');
set(0, 'defaultAxesTickLabelInterpreter', 'latex');

t_sim = 0:Tp:40;
[y_s, t_s] = step(G_s, t_sim);
[y_z, t_z] = step(G_z, t_sim);

fig = figure;
set(fig, 'Units', 'centimeters', 'Position', [2, 2, 12, 8]);

plot(t_s, y_s, 'LineWidth', 1);
hold on;
stairs(t_z, y_z, 'LineWidth', 1);
hold off;

legend('$G(s)$', '$G(z)$', 'Location', 'best');
xlabel('$t\ [s]$');
ylabel('$y(t)$');
grid on;

set(gca, 'FontSize', 10);

drawnow;
ax = gca;
ax.XTickLabel = strrep(ax.XTickLabel, '.', ',');
ax.YTickLabel = strrep(ax.YTickLabel, '.', ',');

exportgraphics(fig, 'zad1_odp_skokowa.pdf', 'ContentType', 'vector');