%% Proyecto ICM3818 - Flujo de aire en un bronquiolo con cavidad alveolar lateral
% Navier-Stokes 2D incompresible, diferencias finitas en malla escalonada (MAC),
% metodo de proyeccion de Chorin. Paredes rigidas (celdas solidas bloqueadas).
%
% Archivos:
%   geometria_bronquiolo.m  malla y mascaras (traduccion de diagrama.ipynb)
%   resolver_chorin.m       integracion temporal hasta estado estacionario
%   postproceso.m           psi, omega, diagnosticos
%   graficar_resultados.m   figuras
clear; clc; close all;

%% Geometria [m]  (mismos valores que diagrama.ipynb)
Lx = 12e-3;  Ly = 12e-3;      % dominio 12 mm x 12 mm
R  = 0.9e-3;                  % semialtura del bronquiolo (alto 2R = 1.8 mm)
r  = 1.75e-3;                 % radio del alveolo
solapamiento = 0.25*r;        % penetracion del circulo en el canal
Nx = 120; Ny = 120;           % celdas (dx = dy = 0.1 mm)

G = geometria_bronquiolo(Nx, Ny, Lx, Ly, R, r, solapamiento);

%% Fluido: aire a 37 C
P.rho = 1.14;                 % [kg/m3]
P.nu  = 1.65e-5;              % [m2/s]
Re    = 10;                   % Re = V0*(2R)/nu
P.V0  = Re*P.nu/(2*R);        % [m/s]

%% Parametros numericos
P.t_max     = 3.0;            % [s] tiempo maximo de simulacion
P.tol       = 1e-6;           % residuo estacionario
P.seguridad = 0.8;            % factor del paso de tiempo
P.n_info    = 2000;

fprintf('Re = %.2f, V0 = %.4f m/s, dx = %.3g mm, celdas fluido = %d\n', ...
    Re, P.V0, G.dx*1e3, nnz(G.fluido));

tic;
S = resolver_chorin(G, P);
D = postproceso(G, S);
fprintf('Tiempo de calculo: %.1f s\n', toc);

%% Diagnosticos
fprintf('max|div u|       = %.2e 1/s\n', D.div_max);
fprintf('Q entrada/salida = %.4e / %.4e m2/s (error %.2e)\n', ...
    D.Q_in, D.Q_out, abs(D.Q_in - D.Q_out)/D.Q_in);
fprintf('Caida de presion = %.4f Pa\n', max(D.p(:)));

%% Figuras
carpeta = fullfile(pwd, 'figs');
graficar_resultados(G, S, D, carpeta, sprintf('_Re%g', Re));
save(fullfile(carpeta, sprintf('resultado_Re%g.mat', Re)), 'G', 'S', 'D');
