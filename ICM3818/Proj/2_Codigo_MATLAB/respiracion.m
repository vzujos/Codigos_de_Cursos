%% Flujo transiente durante un ciclo respiratorio
% Entrada sinusoidal u(0,y,t) = Vmax*sin(2*pi*t/T):
%   0 < t < T/2  inspiracion (aire entra por x = 0)
%   T/2 < t < T  espiracion  (el flujo se invierte y sale por x = 0)
% Se guardan snapshots durante el ciclo para graficar instantes y animar.
clc; close all;   % (sin "clear" para poder fijar Re_max antes de llamar al script)

Lx = 12e-3; Ly = 12e-3; R = 0.9e-3; r = 1.75e-3; solap = 0.25*r;
G = geometria_bronquiolo(120, 120, Lx, Ly, R, r, solap);

P.rho = 1.14; P.nu = 1.65e-5;
if ~exist('Re_max', 'var'), Re_max = 10; end   % Re en el peak de la inspiracion
T_resp = 4.0;                                  % periodo respiratorio [s] (15 resp/min)
Vmax = Re_max*P.nu/(2*R);
P.V0 = Vmax;                                   % escala de velocidad
P.V0_fun = @(t) Vmax*sin(2*pi*t/T_resp);
n_frames = 120;
P.t_guardar = (1:n_frames)*T_resp/n_frames;
P.t_max = T_resp;
P.tol = 0; P.seguridad = 0.8; P.n_info = 5000;

alfa = R*sqrt(2*pi/T_resp/P.nu);               % numero de Womersley
fprintf('Re_max = %g, Vmax = %.4f m/s, T = %g s, Womersley = %.3f\n', Re_max, Vmax, T_resp, alfa);

tic;
S = resolver_chorin(G, P);
fprintf('Tiempo de calculo: %.1f s, %d pasos\n', toc, S.n_pasos);

carpeta = fullfile(pwd, 'figs_respiracion');
if ~exist(carpeta, 'dir'), mkdir(carpeta); end
snaps = S.snaps;  P = rmfield(P, 'V0_fun');
save(fullfile(carpeta, sprintf('respiracion_Re%g.mat', Re_max)), 'G', 'P', 'snaps', 'T_resp', 'Re_max', 'alfa', '-v7');
