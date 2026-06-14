run('zad1.m');

[num, den] = tfdata(G_z, 'v');

a1 = den(2);
a2 = den(3);
b1 = num(2);
b2 = num(3);

kk = 200;
u = ones(kk, 1); % Skok jednostkowy zaczyna sie w t=0 (k=1)
y = zeros(kk, 1);

for k = 3:kk
    if (k - 1 - d) > 0, u_past1 = u(k - 1 - d); else, u_past1 = 0; end
    if (k - 2 - d) > 0, u_past2 = u(k - 2 - d); else, u_past2 = 0; end
    y(k) = -a1*y(k-1) - a2*y(k-2) + b1*u_past1 + b2*u_past2;
end

t = (0:kk-1) * Tp;

set(0, 'defaulttextinterpreter', 'latex');
set(0, 'defaultLegendInterpreter', 'latex');
set(0, 'defaultAxesTickLabelInterpreter', 'latex');

fig = figure;
set(fig, 'Units', 'centimeters', 'Position', [2, 2, 12, 8]);

plot(t, y, 'LineWidth', 1);
xlabel('$t\ [s]$');
ylabel('$y(t)$');
legend("R{\'o}wnanie r{\'o}\.{z}nicowe", 'Location', 'best');
grid on;

set(gca, 'FontSize', 10);

drawnow;
ax = gca;
ax.XTickLabel = strrep(ax.XTickLabel, '.', ',');
ax.YTickLabel = strrep(ax.YTickLabel, '.', ',');

exportgraphics(fig, 'zad2_odp_skokowa_rownanie.pdf', 'ContentType', 'vector');