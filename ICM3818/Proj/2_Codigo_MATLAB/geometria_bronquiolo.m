function G = geometria_bronquiolo(Nx, Ny, Lx, Ly, R, r, solapamiento, y_canal, x_cavidad)
% GEOMETRIA_BRONQUIOLO  Malla cartesiana y clasificacion de celdas.
%
%   G = geometria_bronquiolo(Nx, Ny, Lx, Ly, R, r, solapamiento, y_canal, x_cavidad)
%
%   Traduccion a MATLAB de generar_geometria (diagrama.ipynb).
%   Geometria = rectangulo [0,Lx] x [y_canal-R, y_canal+R]  (bronquiolo)
%             U circulo de radio r centrado en (x_cavidad, y_canal+R+r-solapamiento) (alveolo)
%   Cada celda se clasifica evaluando su centro.
%
%   Convencion de indices: (i,j) = (x,y), i = 1..Nx, j = 1..Ny.
%
%   Salida (struct G):
%     fluido      : Nx x Ny logico, celdas de aire (canal U cavidad)
%     rect, circ  : mascaras de cada componente
%     clases      : 0 solido, 1 canal, 2 cavidad fuera del canal
%     xc, yc      : centros de celda;  xn, yn : nodos (esquinas)
%     dx, dy, y_inf, y_sup, x_c, y_c, apertura = [x_izq x_der]

if nargin < 7 || isempty(solapamiento), solapamiento = 0.18*r; end
if nargin < 8 || isempty(y_canal),      y_canal = Ly/2;       end
if nargin < 9 || isempty(x_cavidad),    x_cavidad = Lx/2;     end

if min([Nx Ny Lx Ly R r]) <= 0
    error('Nx, Ny, Lx, Ly, R y r deben ser positivos.');
end
if ~(solapamiento > 0 && solapamiento < r)
    error('Se requiere 0 < solapamiento < r.');
end

y_inf = y_canal - R;
y_sup = y_canal + R;
x_c = x_cavidad;
y_c = y_sup + r - solapamiento;

if y_inf < 0 || y_sup > Ly, error('El rectangulo debe quedar dentro del dominio.'); end
if x_c - r < 0 || x_c + r > Lx, error('La cavidad debe quedar dentro del dominio en x.'); end
if y_c + r > Ly, error('La cavidad sale del dominio por arriba: aumente Ly o reduzca r.'); end

semi = sqrt(r^2 - (y_c - y_sup)^2);   % semiancho de la apertura alveolo-canal

dx = Lx/Nx;  dy = Ly/Ny;
xn = (0:Nx)*dx;            yn = (0:Ny)*dy;
xc = ((1:Nx) - 0.5)*dx;    yc = ((1:Ny) - 0.5)*dy;
[Xc, Yc] = ndgrid(xc, yc);

rect = (Yc >= y_inf) & (Yc <= y_sup);
circ = (Xc - x_c).^2 + (Yc - y_c).^2 <= r^2;
fluido = rect | circ;

clases = zeros(Nx, Ny);
clases(rect) = 1;
clases(circ & ~rect) = 2;

G = struct('Nx', Nx, 'Ny', Ny, 'Lx', Lx, 'Ly', Ly, 'R', R, 'r', r, ...
    'solapamiento', solapamiento, 'y_canal', y_canal, 'x_cavidad', x_cavidad, ...
    'dx', dx, 'dy', dy, 'xn', xn, 'yn', yn, 'xc', xc, 'yc', yc, ...
    'fluido', fluido, 'rect', rect, 'circ', circ, 'clases', clases, ...
    'y_inf', y_inf, 'y_sup', y_sup, 'x_c', x_c, 'y_c', y_c, ...
    'apertura', [x_c - semi, x_c + semi]);
end
