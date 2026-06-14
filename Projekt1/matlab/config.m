% --- config.m ---
% Ustawienia globalne LaTeX dla wykresów (wymusza poprawne minusy i fonty)
set(0, 'DefaultTextInterpreter', 'latex');
set(0, 'DefaultLegendInterpreter', 'latex');
set(0, 'DefaultAxesTickLabelInterpreter', 'latex');

% Parametry układu otwartego
den = poly([0.5, -3, -2, -4]); 
num = [0, 0, 0, 1, 1.5];
[A, B, C, D] = tf2ss(num, den);

% Parametry symulacji
tkonc = 10;
tkonc_z7 = 15;
krok_max = '1e-3'; % Wymuszony maksymalny krok solvera dla sztywnych równań

% Warunki początkowe
x0_ob = [-4; -2; -2; -1];     
x0_ob_zero = [0; 0; 0; 0];    
x0_obs_zero = [0; 0; 0; 0];   
x0_obs_niezero = [-10; 10; -20; 20];  

% Bieguny
sb_vals = [-1, -2, -4, -6];      
so_vals = [-5, -10, -15, -20];   
sb_aug_vals = [-1, -2, -3];      

% Wybrane bieguny kompromisowe
idx_reg = 2; 
idx_obs = 2;