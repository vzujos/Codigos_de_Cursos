%% Paredes elasticas: flujo constante y ciclo respiratorio
% Requiere: geometria_bronquiolo.m, geometria_elastica.m, resolver_elastico.m,
%           postproceso.m, videos_campos.m
%
% Las rigideces se escogieron para que la deformacion sea visible en la malla
% 120x120 (algunas celdas); no estan calibradas con propiedades del tejido.
clc; close all;

Lx = 12e-3; Ly = 12e-3; R = 0.9e-3; r = 1.75e-3; solap = 0.25*r;
G = geometria_bronquiolo(120, 120, Lx, Ly, R, r, solap);

P.rho = 1.14; P.nu = 1.65e-5;
P.seguridad = 0.8; P.n_info = 5000;
if ~exist('k_pared', 'var'), k_pared = 2000; end   % se puede fijar antes de llamar al script
P.k_canal = k_pared;       % [Pa/m] rigidez de las paredes del canal
P.k_alv   = k_pared;       % [Pa/m] rigidez de la membrana alveolar
sufijo = ''; if k_pared ~= 2000, sufijo = sprintf('_k%g', k_pared); end
P.tau     = 0.05;          % [s]    tiempo de relajacion de la pared
P.p_ext   = 0;             % [Pa]   presion del tejido exterior

carpeta = fullfile(pwd, 'figs_elastico');
if ~exist(carpeta, 'dir'), mkdir(carpeta); end
if ~exist('casos', 'var'), casos = {'estacionario', 'respiracion'}; end

%% 1) Flujo constante Re = 100 (comparable con el caso rigido)
if any(strcmp(casos, 'estacionario'))
    Re = 100; P1 = P;
    P1.V0 = Re*P.nu/(2*R); P1.t_max = 0.6;
    fprintf('--- Elastico estacionario, Re = %g ---\n', Re);
    tic; S = resolver_elastico(G, P1); fprintf('Tiempo: %.1f s\n', toc);
    Ge = G; Ge.fluido = S.fluido; Ge.rect = S.rect; Ge.circ = S.fluido & ~S.rect;
    D = postproceso(Ge, S);
    fprintf('max|div u| = %.2e, Q_in = %.4e, Q_out = %.4e m2/s\n', D.div_max, D.Q_in, D.Q_out);
    fprintf('eta_max = %.3f mm (%.0f%% de R), r = %.3f mm (%+.1f%%)\n', ...
        max(S.eta_sup)*1e3, 100*max(S.eta_sup)/R, S.r*1e3, 100*(S.r/r - 1));
    snaps = struct('t', S.t, 'V0', P1.V0, 'u', single(S.u), 'v', single(S.v), 'p', single(S.p), ...
        'fluido', S.fluido, 'rect', S.rect, 'eta_sup', S.eta_sup, 'r', S.r);
    T_resp = S.t; Re_max = Re; nombre = sprintf('elastico_estacionario_Re%g%s', Re, sufijo);
    P1 = rmfield(P1, {'t_max'});
    save(fullfile(carpeta, [nombre '.mat']), 'G', 'snaps', 'T_resp', 'Re_max', 'nombre', 'S', 'D', '-v7');
end

%% 2) Ciclo respiratorio con paredes elasticas
if any(strcmp(casos, 'respiracion'))
    Re_max = 100; T_resp = 4.0; Vmax = Re_max*P.nu/(2*R);
    P2 = P; P2.V0 = Vmax;
    P2.V0_fun = @(t) Vmax*sin(2*pi*t/T_resp);
    P2.t_guardar = (1:120)*T_resp/120;
    P2.t_max = T_resp;
    fprintf('--- Elastico, ciclo respiratorio Re_max = %g, T = %g s ---\n', Re_max, T_resp);
    tic; S = resolver_elastico(G, P2); fprintf('Tiempo: %.1f s, refactorizaciones: %d\n', toc, S.n_refact);
    snaps = S.snaps; hist = S.hist; nombre = sprintf('elastico_respiracion_Re%g%s', Re_max, sufijo);
    P2 = rmfield(P2, 'V0_fun');
    save(fullfile(carpeta, [nombre '.mat']), 'G', 'snaps', 'hist', 'T_resp', 'Re_max', 'nombre', '-v7');
end
