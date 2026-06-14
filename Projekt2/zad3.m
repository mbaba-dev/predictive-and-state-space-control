run('zad2.m');

[Gm, Pm, Wcg, Wcp] = margin(G_s);
Kk = Gm;
Tk = 2 * pi / Wcg;

disp(['Wzmocnienie krytyczne Kk: ', num2str(Kk)]);
disp(['Okres oscylacji Tk: ', num2str(Tk)]);

Kr = 0.6 * Kk;
Ti = 0.5 * Tk;
Td = 0.12 * Tk;

disp(['Ciagle nastawy PID: Kr = ', num2str(Kr), ', Ti = ', num2str(Ti), ', Td = ', num2str(Td)]);

G_cl_kryt = feedback(Kk * G_s, 1);

t_kryt = 0:0.1:100;
y_kryt = step(G_cl_kryt, t_kryt);

set(0, 'defaulttextinterpreter', 'latex');
set(0, 'defaultLegendInterpreter', 'latex');
set(0, 'defaultAxesTickLabelInterpreter', 'latex');

fig_kryt = figure;
set(fig_kryt, 'Units', 'centimeters', 'Position', [2, 2, 12, 10]);

plot(t_kryt, y_kryt, 'LineWidth', 1);
xlabel('$t\ [s]$');
ylabel('$y(t)$');
legend("Oscylacje krytyczne dla $K = K_k$", 'Location', 'east');
grid on;

set(gca, 'FontSize', 10);

r0 = Kr * (1 + Tp / (2 * Ti) + Td / Tp);
r1 = Kr * (Tp / (2 * Ti) - 2 * Td / Tp - 1);
r2 = Kr * Td / Tp;

disp(['Dyskretne parametry PID: r0 = ', num2str(r0), ', r1 = ', num2str(r1), ', r2 = ', num2str(r2)]);