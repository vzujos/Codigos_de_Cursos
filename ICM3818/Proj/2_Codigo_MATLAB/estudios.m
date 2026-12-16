%% Estudios complementarios: convergencia de malla y barrido de Reynolds
% Requiere: geometria_bronquiolo.m, resolver_chorin.m, postproceso.m, graficar_resultados.m
clear; clc; close all;

Lx = 12e-3; Ly = 12e-3; R = 0.9e-3; r = 1.75e-3; solap = 0.25*r;
P.rho = 1.14; P.nu = 1.65e-5;
P.t_max = 5; P.tol = 1e-6; P.seguridad = 0.8; P.n_info = 0;
carpeta = fullfile(pwd, 'figs');

%% 1) Convergencia de malla (Re = 10)
Re = 10; P.V0 = Re*P.nu/(2*R);
mallas = [60 120 240];
fprintf('\n--- Convergencia de malla, Re = %g ---\n', Re);
fprintf('%6s %8s %10s %10s %12s %20s\n', 'N', 'dx[mm]', 'dp [Pa]', 'dp_an', 'psi_vort/Q', 'centro vortice [mm]');
for N = mallas
    G = geometria_bronquiolo(N, N, Lx, Ly, R, r, solap);
    S = resolver_chorin(G, P);  D = postproceso(G, S);
    M = metricas(G, D, P);
    fprintf('%6d %8.3f %10.5f %10.5f %12.4e      (%.2f, %.2f)\n', N, G.dx*1e3, M.dp, M.dp_an, M.psi_v, M.xv*1e3, M.yv*1e3);
end

%% 2) Barrido de Reynolds (N = 120)
N = 120;
G = geometria_bronquiolo(N, N, Lx, Ly, R, r, solap);
fprintf('\n--- Barrido de Reynolds, N = %d ---\n', N);
fprintf('%6s %10s %10s %10s %12s %20s %8s\n', 'Re', 'V0[m/s]', 'dp [Pa]', 'dp_an', 'psi_vort/Q', 'centro vortice [mm]', 'pasos');
for Re = [1 10 50 100]
    P.V0 = Re*P.nu/(2*R);
    S = resolver_chorin(G, P);  D = postproceso(G, S);
    M = metricas(G, D, P);
    fprintf('%6g %10.4f %10.5f %10.5f %12.4e      (%.2f, %.2f) %8d\n', Re, P.V0, M.dp, M.dp_an, M.psi_v, M.xv*1e3, M.yv*1e3, S.n_pasos);
    graficar_resultados(G, S, D, carpeta, sprintf('_Re%g', Re));
    save(fullfile(carpeta, sprintf('resultado_Re%g.mat', Re)), 'G', 'S', 'D');
    close all;
end

