function animacion_respiracion(archivo_mat, carpeta)
% ANIMACION_RESPIRACION  Video del ciclo respiratorio y figura de instantes.
%
%   animacion_respiracion('figs_respiracion/respiracion_Re10.mat')
%
%   Cada cuadro muestra: presion + vectores de velocidad, lineas de corriente,
%   vorticidad y la velocidad de entrada V0(t) con el instante actual.
%   En MATLAB escribe un MP4 con VideoWriter; en Octave guarda cuadros PNG
%   (se unen despues con ffmpeg).

if nargin < 2, carpeta = fileparts(archivo_mat); end
L = load(archivo_mat);
G = L.G; snaps = L.snaps; T = L.T_resp; Pm = L.P;
nf = numel(snaps);
mm = 1e3;
[xs, ys] = contorno_escalonado(G); xs = xs*mm; ys = ys*mm;
ylim_z = [G.y_inf - 0.4e-3, G.y_c + G.r + 0.3e-3]*mm;

% ---------- post-proceso de todos los cuadros y escalas de color fijas
D = cell(nf, 1);
pmax = 0; wv = [];
for k = 1:nf
    S.u = double(snaps(k).u); S.v = double(snaps(k).v); S.p = double(snaps(k).p);
    S.au = false(G.Nx+1, G.Ny); S.au(2:G.Nx, :) = G.fluido(1:end-1, :) & G.fluido(2:end, :);
    S.av = false(G.Nx, G.Ny+1); S.av(:, 2:G.Ny) = G.fluido(:, 1:end-1) & G.fluido(:, 2:end);
    D{k} = postproceso(G, S);
    pmax = max(pmax, max(abs(D{k}.p(:))));
    w = D{k}.omega; wv = [wv; abs(w(~isnan(w)))]; %#ok<AGROW>
end
wv = sort(wv); wlim = wv(round(0.98*numel(wv)));
Qref = max(abs(cellfun(@(d) d.Q_in, D)));      % caudal maximo del ciclo
plim = max(cellfun(@(d) max(abs(d.psi(d.nodo_fl))), D))/Qref;   % escala fija de psi/Qref
tt = [snaps.t]; VV = [snaps.V0];

es_octave = exist('OCTAVE_VERSION', 'builtin') > 0;
nombre = sprintf('respiracion_Re%g', L.Re_max);
if es_octave
    dir_cuadros = fullfile(carpeta, ['cuadros_' nombre]);
    if ~exist(dir_cuadros, 'dir'), mkdir(dir_cuadros); end
else
    vw = VideoWriter(fullfile(carpeta, [nombre '.mp4']), 'MPEG-4');
    vw.FrameRate = 20; vw.Quality = 95; open(vw);
end

fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', 'Position', [0 0 1280 720]);
for k = 1:nf
    clf(fig);
    dibujar_cuadro(G, D{k}, snaps(k), tt, VV, T, pmax, wlim, xs, ys, ylim_z, L.Re_max, Qref, plim);
    if es_octave
        print(fig, fullfile(dir_cuadros, sprintf('c%04d.png', k)), '-dpng', '-r100');
    else
        writeVideo(vw, getframe(fig));
    end
end
if ~es_octave, close(vw); end

% ---------- figura estatica: lineas de corriente en 6 instantes del ciclo
f2 = figure('Visible', 'off', 'Color', 'w', 'Position', [0 0 1400 900]);
fases = [1/8 1/4 3/8 5/8 3/4 7/8];
for m = 1:numel(fases)
    [~, k] = min(abs(tt - fases(m)*T));
    subplot(3, 2, m);
    dibujar_psi(G, D{k}, xs, ys, ylim_z, Qref, plim);
    title(sprintf('t = %.2f s (t/T = %.3f), V_0 = %+.3f m/s', tt(k), tt(k)/T, VV(k)));
end
print(f2, fullfile(carpeta, [nombre '_instantes_psi.png']), '-dpng', '-r150');
close all;
end


function dibujar_cuadro(G, D, snap, tt, VV, T, pmax, wlim, xs, ys, ylim_z, Re_max, Qref, plim)
mm = 1e3;
xc = G.xc*mm; yc = G.yc*mm; xn = G.xn*mm; yn = G.yn*mm;
fase = 'inspiracion'; if snap.V0 < 0, fase = 'espiracion'; end

ax1 = subplot(2, 2, 1);
campo_mascara(xc, yc, D.p', mapa_defecto(), [-pmax pmax]); hold on;
k = 3;
quiver(xc(1:k:end), yc(1:k:end), D.uc(1:k:end, 1:k:end)', D.vc(1:k:end, 1:k:end)', 1.5, 'k');
plot(xs, ys, 'k-', 'LineWidth', 1);
axis equal; xlim([0 G.Lx*mm]); ylim(ylim_z);
cb = colorbar; ylabel(cb, 'p [Pa]'); title('Presion y velocidad'); ylabel('y [mm]');

ax2 = subplot(2, 2, 2);
dibujar_psi(G, D, xs, ys, ylim_z, Qref, plim); title('Lineas de corriente \psi');

ax3 = subplot(2, 2, 3);
w = D.omega; wc = max(min(w, wlim), -wlim); wc(isnan(w)) = NaN;
campo_mascara(xn, yn, wc', mapa_div(), [-wlim wlim]); hold on;
plot(xs, ys, 'k-', 'LineWidth', 1);
axis equal; xlim([0 G.Lx*mm]); ylim(ylim_z);
cb = colorbar; ylabel(cb, '\omega [1/s]'); title('Vorticidad \omega');
xlabel('x [mm]'); ylabel('y [mm]');

ax4 = subplot(2, 2, 4);
tc = linspace(0, T, 400);
plot(tc, max(VV)*sin(2*pi*tc/T), 'b-', 'LineWidth', 1.2); hold on;
plot(snap.t, snap.V0, 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 8);
plot([0 T], [0 0], 'k:');
xlim([0 T]); grid on; xlabel('t [s]'); ylabel('V_0(t) [m/s]');
title(sprintf('t = %.2f s  (%s)', snap.t, fase));
text(0.02*T, -0.85*max(VV), sprintf('Re_{max} = %g,  T = %g s', Re_max, T));
end


function dibujar_psi(G, D, xs, ys, ylim_z, Qref, plim) %#ok<INUSD>
% Lineas de corriente: azul = canal (niveles de 0 a Q(t)), rojo = vortice alveolar.
mm = 1e3;
xn = G.xn*mm; yn = G.yn*mm;
psi = D.psi; psi(~D.nodo_fl) = NaN;
Q = D.Q_in;
[~, YN] = ndgrid(G.xn, G.yn);
enAlv = D.nodo_fl & YN > G.y_sup;
if abs(Q) > 1e-12
    contour(xn, yn, psi', sort(linspace(0, Q, 12)), 'b', 'LineWidth', 0.9);
end
hold on;
pa = psi(enAlv);
if ~isempty(pa) && max(pa) > min(pa)
    na = linspace(min(pa), max(pa), 12); na = na(2:end-1);
    psi_a = psi; psi_a(~enAlv) = NaN;
    contour(xn, yn, psi_a', na, 'r', 'LineWidth', 0.8);
end
plot(xs, ys, 'k-', 'LineWidth', 1);
axis equal; xlim([0 G.Lx*mm]); ylim(ylim_z);
end


function c = mapa_defecto()
% Colormap por defecto de MATLAB (parula); Octave no lo trae y usa viridis.
try
    c = parula(256);
catch
    c = viridis(256);
end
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


function c = mapa_div()
n = 128; a = linspace(0, 1, n)';
c = [[a, a, ones(n, 1)]; [ones(n, 1), flipud(a), flipud(a)]];
end


function [xs, ys] = contorno_escalonado(G)
F = G.fluido; [Nx, Ny] = size(F); xn = G.xn; yn = G.yn;
Fp = false(Nx+2, Ny+2); Fp(2:end-1, 2:end-1) = F;
xs = []; ys = [];
[I, J] = find(F);
for m = 1:numel(I)
    i = I(m); j = J(m);
    x0 = xn(i); x1 = xn(i+1); y0 = yn(j); y1 = yn(j+1);
    if ~Fp(i, j+1) && i > 1,    xs = [xs x0 x0 NaN]; ys = [ys y0 y1 NaN]; end %#ok<AGROW>
    if ~Fp(i+2, j+1) && i < Nx, xs = [xs x1 x1 NaN]; ys = [ys y0 y1 NaN]; end %#ok<AGROW>
    if ~Fp(i+1, j),   xs = [xs x0 x1 NaN]; ys = [ys y0 y0 NaN]; end %#ok<AGROW>
    if ~Fp(i+1, j+2), xs = [xs x0 x1 NaN]; ys = [ys y1 y1 NaN]; end %#ok<AGROW>
end
end
