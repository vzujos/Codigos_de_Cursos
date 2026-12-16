function graficar_resultados(G, S, D, carpeta, etiqueta)
% GRAFICAR_RESULTADOS  Figuras pedidas en el enunciado + validacion.
%   1) geometria discretizada     2) presion + vectores (u,v)
%   3) lineas de corriente psi    4) vorticidad omega
%   5) detalle del alveolo  6) validacion: perfil de Poiseuille y convergencia
% Si 'carpeta' no esta vacia, guarda PNG con el sufijo 'etiqueta'.

if nargin < 4, carpeta = ''; end
if nargin < 5, etiqueta = ''; end

mm = 1e3;                                   % graficar en mm
xc = G.xc*mm; yc = G.yc*mm; xn = G.xn*mm; yn = G.yn*mm;
[xs, ys] = contorno_escalonado(G);  xs = xs*mm; ys = ys*mm;
ylim_z = [G.y_inf - 0.6e-3, G.y_c + G.r + 0.4e-3]*mm;   % zoom a la zona fluida
ylim_z = [max(ylim_z(1), 0), min(ylim_z(2), G.Ly*mm)];
Re = S.P.V0*2*G.R/S.P.nu;
tit = sprintf('Re = %.3g', Re);

% ------------------------------------------------------------- 1 geometria
f1 = figure('Visible', 'off', 'Position', [100 100 900 600]);
imagesc(xc, yc, G.clases'); axis xy equal tight; hold on;
colormap(gca, [0.95 0.81 0.67; 0.79 0.87 0.93; 0.61 0.79 0.95]);
caxis([-0.5 2.5]);
plot(xs, ys, 'k-', 'LineWidth', 1.2);
xlabel('x [mm]'); ylabel('y [mm]');
title(sprintf('Geometria discretizada (%d x %d celdas, %d fluidas)', G.Nx, G.Ny, nnz(G.fluido)));
cb = colorbar; set(cb, 'YTick', [0 1 2], 'YTickLabel', {'Solido', 'Canal', 'Alveolo'});
guardar(f1, carpeta, ['geometria' etiqueta]);

% --------------------------------------------------- 2 presion + vectores
f2 = figure('Visible', 'off', 'Position', [100 100 1000 650]);
campo_mascara(xc, yc, D.p', mapa_color()); hold on;
cb = colorbar; ylabel(cb, 'p [Pa]');
k = max(1, round(G.Nx/50));
Xq = xc(1:k:end); Yq = yc(1:k:end);
U = D.uc(1:k:end, 1:k:end)'; V = D.vc(1:k:end, 1:k:end)';
quiver(Xq, Yq, U, V, 1.5, 'k');
plot(xs, ys, 'k-', 'LineWidth', 1.2);
axis equal; xlim([0 G.Lx*mm]); ylim(ylim_z);
xlabel('x [mm]'); ylabel('y [mm]');
title(['Presion p(x,y) y campo de velocidades (u,v), ' tit]);
guardar(f2, carpeta, ['presion_velocidad' etiqueta]);

% -------------------------------------------------- 3 lineas de corriente
f3 = figure('Visible', 'off', 'Position', [100 100 1000 650]);
psi = D.psi; psi(~D.nodo_fl) = NaN;
Qc = D.Q_in;                                     % psi en la pared superior del canal
niv_canal = linspace(0, Qc, 12);
% en el alveolo psi difiere muy poco de Qc: se agregan niveles finos
enAlv = false(size(psi));
[XN, YN] = ndgrid(G.xn, G.yn);
enAlv(D.nodo_fl & YN > G.y_sup) = true;
pa = psi(enAlv);
if ~isempty(pa) && (max(pa) - min(pa)) > 0
    niv_alv = linspace(min(pa), max(pa), 14);
    niv_alv = niv_alv(2:end-1);
else
    niv_alv = [];
end
contour(xn, yn, psi', niv_canal, 'b', 'LineWidth', 1.0); hold on;
if ~isempty(niv_alv)
    psi_a = psi; psi_a(~enAlv) = NaN;
    contour(xn, yn, psi_a', niv_alv, 'r', 'LineWidth', 0.9);
end
plot(xs, ys, 'k-', 'LineWidth', 1.2);
axis equal; xlim([0 G.Lx*mm]); ylim(ylim_z);
xlabel('x [mm]'); ylabel('y [mm]');
title({['Lineas de corriente \psi(x,y), ' tit], ...
       'azul: niveles de 0 a Q (canal);  rojo: niveles finos dentro del alveolo'});
guardar(f3, carpeta, ['lineas_corriente' etiqueta]);

% ---------------------------------------------------------- 4 vorticidad
f4 = figure('Visible', 'off', 'Position', [100 100 1000 650]);
w = D.omega;
wv = sort(abs(w(~isnan(w))));
wlim = wv(max(1, round(0.98*numel(wv))));         % recorta picos de las esquinas
wc = max(min(w, wlim), -wlim); wc(isnan(w)) = NaN;
campo_mascara(xn, yn, wc', mapa_divergente(), [-wlim wlim]); hold on;
cb = colorbar; ylabel(cb, '\omega [1/s]');
plot(xs, ys, 'k-', 'LineWidth', 1.2);
axis equal; xlim([0 G.Lx*mm]); ylim(ylim_z);
xlabel('x [mm]'); ylabel('y [mm]');
title(['Vorticidad \omega(x,y) = \partial v/\partial x - \partial u/\partial y, ' tit]);
guardar(f4, carpeta, ['vorticidad' etiqueta]);

% ------------------------------------------- 5 zoom al alveolo (|V|/V0)
f6 = figure('Visible', 'off', 'Position', [100 100 800 750]);
rapidez = sqrt(D.uc.^2 + D.vc.^2)/S.P.V0;
campo_mascara(xc, yc, log10(rapidez'), mapa_color()); hold on;
cb = colorbar; ylabel(cb, 'log_{10}(|V|/V_0)');
k = max(1, round(G.Nx/60));
U = D.uc(1:k:end, 1:k:end)'; V = D.vc(1:k:end, 1:k:end)';
mag = sqrt(U.^2 + V.^2); mag(mag == 0) = 1;
quiver(xc(1:k:end), yc(1:k:end), U./mag, V./mag, 0.5, 'k');   % flechas unitarias
plot(xs, ys, 'k-', 'LineWidth', 1.2);
axis equal; xlim(([G.x_c - G.r, G.x_c + G.r] + [-0.3 0.3]*1e-3)*mm);
ylim([G.y_inf - 0.2e-3, G.y_c + G.r + 0.2e-3]*mm);
xlabel('x [mm]'); ylabel('y [mm]');
title({['Detalle del alveolo, ' tit], 'color: rapidez (escala log), flechas: solo direccion'});
guardar(f6, carpeta, ['zoom_alveolo' etiqueta]);

% ----------------------------------------------------------- 6 validacion
f5 = figure('Visible', 'off', 'Position', [100 100 1100 450]);
subplot(1, 2, 1);
x_perfil = 0.5*(G.x_c + G.r + G.Lx);              % entre la cavidad y la salida
[~, ip] = min(abs(G.xn - x_perfil));
j = find(S.au(ip, :));
y = G.yc(j); yy = linspace(G.y_inf, G.y_sup, 200);
u_an = 1.5*S.P.V0*(1 - ((yy - G.y_canal)/G.R).^2);
plot(S.u(ip, j)/S.P.V0, y*mm, 'bo', u_an/S.P.V0, yy*mm, 'k-');
xlabel('u / V_0'); ylabel('y [mm]'); grid on;
legend('numerico', 'Poiseuille', 'Location', 'southoutside');
title(sprintf('Perfil en x = %.2f mm', G.xn(ip)*mm));
subplot(1, 2, 2);
semilogy(S.hist_t, S.hist_res, 'b-'); grid on;
xlabel('t [s]'); ylabel('residuo |\partial u/\partial t| T_{ref}/V_0');
title('Convergencia al estado estacionario');
guardar(f5, carpeta, ['validacion' etiqueta]);
end


function [xs, ys] = contorno_escalonado(G)
% Aristas de celda que separan fluido de solido (contorno escalonado).
F = G.fluido; [Nx, Ny] = size(F); xn = G.xn; yn = G.yn;
Fp = false(Nx+2, Ny+2); Fp(2:end-1, 2:end-1) = F;
xs = []; ys = [];
[I, J] = find(F);
for m = 1:numel(I)
    i = I(m); j = J(m);
    x0 = xn(i); x1 = xn(i+1); y0 = yn(j); y1 = yn(j+1);
    if ~Fp(i, j+1) && i > 1,   xs = [xs x0 x0 NaN]; ys = [ys y0 y1 NaN]; end %#ok<AGROW>
    if ~Fp(i+2, j+1) && i < Nx, xs = [xs x1 x1 NaN]; ys = [ys y0 y1 NaN]; end %#ok<AGROW>
    if ~Fp(i+1, j),   xs = [xs x0 x1 NaN]; ys = [ys y0 y0 NaN]; end %#ok<AGROW>
    if ~Fp(i+1, j+2), xs = [xs x0 x1 NaN]; ys = [ys y1 y1 NaN]; end %#ok<AGROW>
end
end


function campo_mascara(x, y, Z, cmap, lim)
% Dibuja un campo escalar; las celdas NaN (solido) se muestran en gris.
% (Se agrega un color gris al inicio del mapa: funciona igual en MATLAB y Octave.)
if nargin < 5 || isempty(lim), lim = [min(Z(:)), max(Z(:))]; end
if ~(lim(2) > lim(1)), lim = lim + [-1 1]*max(abs(lim(1)), 1e-12); end
n = size(cmap, 1);
paso = (lim(2) - lim(1))/n;
Z(isnan(Z)) = lim(1) - paso/2;
imagesc(x, y, Z); axis xy;
colormap(gca, [0.85 0.85 0.85; cmap]);
caxis([lim(1) - paso, lim(2)]);
end


function fondo_solido(G, xc, yc)
% Pinta el solido en gris y el fluido en blanco con una imagen RGB.
rgb = ones(G.Ny, G.Nx, 3);
g = 0.85*ones(G.Ny, G.Nx); w = ones(G.Ny, G.Nx);
solido = ~G.fluido';
for k = 1:3
    capa = w; capa(solido) = g(solido); rgb(:, :, k) = capa;
end
image(xc, yc, rgb); axis xy;
end


function c = mapa_color()
try
    c = parula(256);
catch
    c = viridis(256);
end
end


function c = mapa_divergente()
% azul - blanco - rojo
n = 128;
a = linspace(0, 1, n)';
azul = [a, a, ones(n, 1)];
rojo = [ones(n, 1), flipud(a), flipud(a)];
c = [azul; rojo];
end


function guardar(fig, carpeta, nombre)
if ~isempty(carpeta)
    if ~exist(carpeta, 'dir'), mkdir(carpeta); end
    print(fig, fullfile(carpeta, [nombre '.png']), '-dpng', '-r200');
end
end
