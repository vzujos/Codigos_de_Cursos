function graficar_elastico(sufijo)
% GRAFICAR_ELASTICO  Figuras del caso con paredes elasticas.
% Requiere haber corrido elastico.m. Genera en figs_elastico/:
%   rigido_vs_elastico_Re100.png, deformacion_ciclo.png, elastico_instantes_psi.png
%   graficar_elastico('_k6000') usa los archivos de otra rigidez.
if nargin < 1, sufijo = ''; end
close all;
carpeta = fullfile(pwd, 'figs_elastico');
mm = 1e3;

%% 1) Rigido vs elastico, flujo constante Re = 100
archivo = fullfile(carpeta, ['elastico_estacionario_Re100' sufijo '.mat']);
if exist(archivo, 'file')
E = load(archivo);
G = E.G;
P.rho = 1.14; P.nu = 1.65e-5; P.V0 = 100*P.nu/(2*G.R);
P.t_max = 5; P.tol = 1e-6; P.seguridad = 0.8; P.n_info = 0;
Sr = resolver_chorin(G, P);  Dr = postproceso(G, Sr);
Ge = G; Ge.fluido = E.S.fluido; Ge.rect = E.S.rect; Ge.circ = E.S.fluido & ~E.S.rect;
De = E.D;
pmax = max([max(abs(Dr.p(:))), max(abs(De.p(:)))]);

f1 = figure('Visible', 'off', 'Color', 'w', 'Position', [0 0 1300 900]);
casos = {G, Dr, 'Paredes rigidas'; Ge, De, 'Paredes elasticas'};
for c = 1:2
    Gc = casos{c, 1}; Dc = casos{c, 2};
    subplot(2, 2, c);
    panel_presion(Gc, Dc, pmax); title([casos{c, 3} ': presion y velocidad, Re = 100']);
    subplot(2, 2, c + 2);
    panel_corriente(Gc, Dc); title([casos{c, 3} ': lineas de corriente']);
end
print(f1, fullfile(carpeta, ['rigido_vs_elastico_Re100' sufijo '.png']), '-dpng', '-r150');
end

%% 2) Deformacion de la pared durante el ciclo respiratorio
R = load(fullfile(carpeta, ['elastico_respiracion_Re100' sufijo '.mat']));
h = R.hist; T = R.T_resp; G = R.G;
f2 = figure('Visible', 'off', 'Color', 'w', 'Position', [0 0 1100 800]);
subplot(3, 1, 1);
plot(h(:, 1), h(:, 2), 'b-', 'LineWidth', 1.3); grid on; xlim([0 T]);
ylabel('V_0(t) [m/s]'); title('Velocidad de entrada');
subplot(3, 1, 2);
plot(h(:, 1), h(:, 3)*mm, 'k-', 'LineWidth', 1.3); grid on; xlim([0 T]);
ylabel('\eta(x_c, t) [mm]'); title('Desplazamiento de la pared del canal en x = 6 mm (positivo: hacia afuera)');
subplot(3, 1, 3);
plot(h(:, 1), (h(:, 4)/G.r - 1)*100, 'r-', 'LineWidth', 1.3); grid on; xlim([0 T]);
xlabel('t [s]'); ylabel('\Delta r / r_0 [%]'); title('Cambio del radio alveolar');
print(f2, fullfile(carpeta, ['deformacion_ciclo' sufijo '.png']), '-dpng', '-r150');

%% 3) Lineas de corriente en seis instantes del ciclo elastico
snaps = R.snaps; tt = [snaps.t]; VV = [snaps.V0];
f3 = figure('Visible', 'off', 'Color', 'w', 'Position', [0 0 1400 900]);
fases = [1/8 1/4 3/8 5/8 3/4 7/8];
for m = 1:numel(fases)
    [~, k] = min(abs(tt - fases(m)*T));
    Gk = G; Gk.fluido = snaps(k).fluido; Gk.rect = snaps(k).rect; Gk.circ = Gk.fluido & ~Gk.rect;
    S.u = double(snaps(k).u); S.v = double(snaps(k).v); S.p = double(snaps(k).p);
    S.au = false(G.Nx+1, G.Ny); S.au(2:G.Nx, :) = Gk.fluido(1:end-1, :) & Gk.fluido(2:end, :);
    S.av = false(G.Nx, G.Ny+1); S.av(:, 2:G.Ny) = Gk.fluido(:, 1:end-1) & Gk.fluido(:, 2:end);
    Dk = postproceso(Gk, S);
    subplot(3, 2, m);
    panel_corriente(Gk, Dk);
    title(sprintf('t = %.2f s (t/T = %.3f), V_0 = %+.3f m/s', tt(k), tt(k)/T, VV(k)));
end
print(f3, fullfile(carpeta, ['elastico_instantes_psi' sufijo '.png']), '-dpng', '-r150');
close all;
end


function panel_presion(G, D, pmax)
mm = 1e3;
xc = G.xc*mm; yc = G.yc*mm;
Z = D.p'; cmap = mapa_defecto(); n = size(cmap, 1);
lim = [-pmax pmax]; paso = diff(lim)/n; Z(isnan(Z)) = lim(1) - paso/2;
imagesc(xc, yc, Z); axis xy; colormap(gca, [0.85 0.85 0.85; cmap]); caxis([lim(1) - paso, lim(2)]);
hold on; k = 3;
quiver(xc(1:k:end), yc(1:k:end), D.uc(1:k:end, 1:k:end)', D.vc(1:k:end, 1:k:end)', 1.5, 'k');
cb = colorbar; ylabel(cb, 'p [Pa]');
contorno(G); ejes(G);
end


function panel_corriente(G, D)
mm = 1e3;
xn = G.xn*mm; yn = G.yn*mm;
rgb = ones(G.Ny, G.Nx, 3); sol = ~G.fluido';
for k = 1:3, capa = ones(G.Ny, G.Nx); capa(sol) = 0.85; rgb(:, :, k) = capa; end
image(G.xc*mm, G.yc*mm, rgb); axis xy; hold on;
psi = D.psi; psi(~D.nodo_fl) = NaN; Q = D.Q_in;
A = false(G.Nx+2, G.Ny+2); A(2:end-1, 2:end-1) = G.fluido & ~G.rect;
enAlv = A(1:end-1, 1:end-1) | A(2:end, 1:end-1) | A(1:end-1, 2:end) | A(2:end, 2:end);
if abs(Q) > 1e-12, contour(xn, yn, psi', sort(linspace(0, Q, 12)), 'b', 'LineWidth', 1.0); end
pa = psi(enAlv);
if ~isempty(pa) && max(pa) > min(pa)
    na = linspace(min(pa), max(pa), 12); na = na(2:end-1);
    psi_a = psi; psi_a(~enAlv) = NaN;
    contour(xn, yn, psi_a', na, 'r', 'LineWidth', 0.9);
end
contorno(G); ejes(G);
end


function contorno(G)
mm = 1e3; F = G.fluido; [Nx, Ny] = size(F); xn = G.xn*mm; yn = G.yn*mm;
Fp = false(Nx+2, Ny+2); Fp(2:end-1, 2:end-1) = F;
fila = @(a) reshape(a, 1, []);
[I, J] = find(xor(Fp(2:Nx, 2:end-1), Fp(3:Nx+1, 2:end-1)));
xs = [fila(xn(I+1)); fila(xn(I+1)); NaN(1, numel(I))]; ys = [fila(yn(J)); fila(yn(J+1)); NaN(1, numel(J))];
[I, J] = find(xor(Fp(2:end-1, 1:Ny+1), Fp(2:end-1, 2:Ny+2)));
xs = [xs(:); reshape([fila(xn(I)); fila(xn(I+1)); NaN(1, numel(I))], [], 1)];
ys = [ys(:); reshape([fila(yn(J)); fila(yn(J)); NaN(1, numel(J))], [], 1)];
plot(xs, ys, 'k-', 'LineWidth', 1.1);
end


function ejes(G)
mm = 1e3;
axis equal; xlim([0 G.Lx*mm]); ylim([4.4 11.2]);
xlabel('x [mm]'); ylabel('y [mm]');
end


function c = mapa_defecto()
try
    c = parula(256);
catch
    c = viridis(256);
end
end
