function videos_campos(archivo_mat, carpeta)
% VIDEOS_CAMPOS  Un video separado por campo para el ciclo respiratorio.
%
%   videos_campos('figs_respiracion/respiracion_Re100.mat')
%
%   Genera tres videos (o tres carpetas de cuadros PNG en Octave):
%     <nombre>_presion.mp4      presion p(x,y,t) + vectores de velocidad
%     <nombre>_corriente.mp4    lineas de corriente psi (azul: canal, rojo: alveolo)
%     <nombre>_vorticidad.mp4   vorticidad omega
%   Cada cuadro incluye abajo la velocidad de entrada V0(t) con el instante actual.
%   Funciona tambien con paredes elasticas: si cada snapshot trae su propia
%   mascara de fluido (campos 'fluido' y 'rect'), la geometria se actualiza
%   cuadro a cuadro.

if nargin < 2, carpeta = fileparts(archivo_mat); end
L = load(archivo_mat);
G0 = L.G; snaps = L.snaps; T = L.T_resp;
nf = numel(snaps);
mm = 1e3;
if isfield(L, 'nombre'), nombre = L.nombre; else, nombre = sprintf('respiracion_Re%g', L.Re_max); end
elastico = isfield(snaps, 'fluido');

% ---------- post-proceso de todos los cuadros y escalas fijas en el ciclo
D = cell(nf, 1); Gk = cell(nf, 1);
pmax = 0; wv = []; ytop = G0.y_c + G0.r; ybot = G0.y_inf;
for k = 1:nf
    G = G0;
    if elastico
        G.fluido = snaps(k).fluido; G.rect = snaps(k).rect; G.circ = G.fluido & ~G.rect;
    end
    Gk{k} = G;
    S.u = double(snaps(k).u); S.v = double(snaps(k).v); S.p = double(snaps(k).p);
    S.au = false(G.Nx+1, G.Ny); S.au(2:G.Nx, :) = G.fluido(1:end-1, :) & G.fluido(2:end, :);
    S.av = false(G.Nx, G.Ny+1); S.av(:, 2:G.Ny) = G.fluido(:, 1:end-1) & G.fluido(:, 2:end);
    D{k} = postproceso(G, S);
    pmax = max(pmax, max(abs(D{k}.p(:))));
    w = D{k}.omega; wv = [wv; abs(w(~isnan(w)))]; %#ok<AGROW>
    [~, jj] = find(G.fluido);
    ytop = max(ytop, G.yn(max(jj)+1)); ybot = min(ybot, G.yn(min(jj)));
end
wv = sort(wv); wlim = wv(round(0.98*numel(wv)));
tt = [snaps.t]; VV = [snaps.V0];
ylim_z = [ybot - 0.4e-3, ytop + 0.3e-3]*mm;

campos = {'presion', 'corriente', 'vorticidad'};
es_octave = exist('OCTAVE_VERSION', 'builtin') > 0;
for c = 1:numel(campos)
    base = [nombre '_' campos{c}];
    if es_octave
        dir_cuadros = fullfile(carpeta, ['cuadros_' base]);
        if ~exist(dir_cuadros, 'dir'), mkdir(dir_cuadros); end
    else
        vw = VideoWriter(fullfile(carpeta, [base '.mp4']), 'MPEG-4');
        vw.FrameRate = 20; vw.Quality = 95; open(vw);
    end
    fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', 'Position', [0 0 1280 720]);
    for k = 1:nf
        clf(fig);
        ax1 = axes('Position', [0.07 0.33 0.80 0.58]);
        dibujar_campo(campos{c}, Gk{k}, D{k}, pmax, wlim, ylim_z);
        fase = 'inspiracion'; if snaps(k).V0 < 0, fase = 'espiracion'; end
        title(ax1, sprintf('%s   |   t = %.2f s (%s)   |   Re_{max} = %g', ...
            titulo_campo(campos{c}), tt(k), fase, L.Re_max), 'FontSize', 13);
        ax2 = axes('Position', [0.07 0.08 0.80 0.15]);
        tc = linspace(0, T, 400);
        plot(ax2, tc, max(VV)*sin(2*pi*tc/T), 'b-', 'LineWidth', 1.2); hold(ax2, 'on');
        plot(ax2, tt(k), VV(k), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 7);
        plot(ax2, [0 T], [0 0], 'k:');
        xlim(ax2, [0 T]); grid(ax2, 'on');
        xlabel(ax2, 't [s]'); ylabel(ax2, 'V_0(t) [m/s]');
        if es_octave
            print(fig, fullfile(dir_cuadros, sprintf('c%04d.png', k)), '-dpng', '-r100');
        else
            writeVideo(vw, getframe(fig));
        end
    end
    if ~es_octave, close(vw); end
    close(fig);
end
end


function s = titulo_campo(c)
switch c
    case 'presion',    s = 'Presion p [Pa] y velocidad (u,v)';
    case 'corriente',  s = 'Lineas de corriente \psi';
    case 'vorticidad', s = 'Vorticidad \omega [1/s]';
end
end


function dibujar_campo(c, G, D, pmax, wlim, ylim_z)
mm = 1e3;
xc = G.xc*mm; yc = G.yc*mm; xn = G.xn*mm; yn = G.yn*mm;
[xs, ys] = contorno_escalonado(G); xs = xs*mm; ys = ys*mm;
switch c
    case 'presion'
        campo_mascara(xc, yc, D.p', mapa_defecto(), [-pmax pmax]); hold on;
        k = 3;
        quiver(xc(1:k:end), yc(1:k:end), D.uc(1:k:end, 1:k:end)', D.vc(1:k:end, 1:k:end)', 1.5, 'k');
        cb = colorbar; ylabel(cb, 'p [Pa]');
    case 'corriente'
        fondo_solido(G, xc, yc); hold on;
        psi = D.psi; psi(~D.nodo_fl) = NaN;
        Q = D.Q_in;
        % nodos del alveolo: tocan alguna celda de cavidad fuera del canal
        A = false(G.Nx+2, G.Ny+2); A(2:end-1, 2:end-1) = G.fluido & ~G.rect;
        enAlv = A(1:end-1, 1:end-1) | A(2:end, 1:end-1) | A(1:end-1, 2:end) | A(2:end, 2:end);
        if abs(Q) > 1e-12
            contour(xn, yn, psi', sort(linspace(0, Q, 12)), 'b', 'LineWidth', 1.0);
        end
        pa = psi(enAlv);
        if ~isempty(pa) && max(pa) > min(pa)
            na = linspace(min(pa), max(pa), 12); na = na(2:end-1);
            psi_a = psi; psi_a(~enAlv) = NaN;
            contour(xn, yn, psi_a', na, 'r', 'LineWidth', 0.9);
        end
    case 'vorticidad'
        w = D.omega; wc = max(min(w, wlim), -wlim); wc(isnan(w)) = NaN;
        campo_mascara(xn, yn, wc', mapa_div(), [-wlim wlim]); hold on;
        cb = colorbar; ylabel(cb, '\omega [1/s]');
end
plot(xs, ys, 'k-', 'LineWidth', 1.2);
axis equal; xlim([0 G.Lx*mm]); ylim(ylim_z);
xlabel('x [mm]'); ylabel('y [mm]');
end


function fondo_solido(G, xc, yc)
rgb = ones(G.Ny, G.Nx, 3); sol = ~G.fluido';
for k = 1:3, capa = ones(G.Ny, G.Nx); capa(sol) = 0.85; rgb(:, :, k) = capa; end
image(xc, yc, rgb); axis xy;
end


function campo_mascara(x, y, Z, cmap, lim)
if nargin < 5 || isempty(lim), lim = [min(Z(:)), max(Z(:))]; end
if ~(lim(2) > lim(1)), lim = lim + [-1 1]*max(abs(lim(1)), 1e-12); end
n = size(cmap, 1); paso = (lim(2) - lim(1))/n;
Z(isnan(Z)) = lim(1) - paso/2;
imagesc(x, y, Z); axis xy;
colormap(gca, [0.85 0.85 0.85; cmap]);
caxis([lim(1) - paso, lim(2)]);
end


function c = mapa_defecto()
% Colormap por defecto de MATLAB (parula); Octave no lo trae y usa viridis.
try
    c = parula(256);
catch
    c = viridis(256);
end
end


function c = mapa_div()
n = 128; a = linspace(0, 1, n)';
c = [[a, a, ones(n, 1)]; [ones(n, 1), flipud(a), flipud(a)]];
end


function [xs, ys] = contorno_escalonado(G)
% Aristas de celda entre fluido y solido (sin los bordes abiertos x=0, x=Lx).
F = G.fluido; [Nx, Ny] = size(F); xn = G.xn; yn = G.yn;
Fp = false(Nx+2, Ny+2); Fp(2:end-1, 2:end-1) = F;
% caras verticales: entre (i-1,j) e (i,j), i = 2..Nx
cv = xor(Fp(2:Nx, 2:end-1), Fp(3:Nx+1, 2:end-1));        % (Nx-1) x Ny
[I, J] = find(cv);
fila = @(a) reshape(a, 1, []);
xv = [fila(xn(I+1)); fila(xn(I+1)); NaN(1, numel(I))];
yv = [fila(yn(J)); fila(yn(J+1)); NaN(1, numel(J))];
% caras horizontales: entre (i,j-1) e (i,j), j = 1..Ny+1
ch = xor(Fp(2:end-1, 1:Ny+1), Fp(2:end-1, 2:Ny+2));      % Nx x (Ny+1)
[I, J] = find(ch);
xh = [fila(xn(I)); fila(xn(I+1)); NaN(1, numel(I))];
yh = [fila(yn(J)); fila(yn(J)); NaN(1, numel(J))];
xs = [xv(:); xh(:)]'; ys = [yv(:); yh(:)]';
end
