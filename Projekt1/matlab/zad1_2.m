clear all; close all;
config;

disp('--- ZADANIA 1 i 2 ---');
disp('Macierze przestrzeni stanu:');
A, B, C, D

disp('Sprawdzenie numeryczne (ss2tf):');
[num_num, den_num] = ss2tf(A, B, C, D);
printsys(num_num, den_num, 's');

disp('Sprawdzenie symboliczne:');
syms s
I = eye(4);
G_sym = C * inv(s*I - A) * B + D;
G_sym = simplify(G_sym);
G_sym = collect(G_sym, s);
pretty(G_sym)