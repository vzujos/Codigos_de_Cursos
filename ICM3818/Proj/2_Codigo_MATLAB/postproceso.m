function D = postproceso(G, S)
% POSTPROCESO  Campos derivados a partir de la solucion MAC.
%
%   D.uc, D.vc   velocidades en centros de celda (NaN en solido)
%   D.p          presion en centros (NaN en solido)
%   D.psi        funcion de corriente en nodos: psi(i,j+1) = psi(i,j) + u(i,j)*dy
%   D.omega      vorticidad en nodos: dv/dx - du/dy (NaN fuera del fluido)
%   D.nodo_fl    nodos que tocan al menos una celda fluido
%   D.div_max    max |div(u)| en celdas fluido
%   D.Q_in, D.Q_out  caudales por unidad de profundidad [m2/s]

Nx = G.Nx; Ny = G.Ny; dx = G.dx; dy = G.dy; F = G.fluido;
u = S.u; v = S.v;

uc = 0.5*(u(1:Nx, :) + u(2:Nx+1, :));
vc = 0.5*(v(:, 1:Ny) + v(:, 2:Ny+1));
pc = S.p;
uc(~F) = NaN; vc(~F) = NaN; pc(~F) = NaN;

% ---- funcion de corriente (exacta para el campo discreto sin divergencia)
psi = zeros(Nx+1, Ny+1);
psi(:, 2:end) = cumsum(u, 2)*dy;

% ---- vorticidad en nodos interiores (i=2..Nx, j=2..Ny)
% u por arriba/abajo del nodo y v a derecha/izquierda; si una cara es
% inactiva (pared) se usa el fantasma = -valor activo (no deslizamiento).
uA = u(2:Nx, 2:Ny);   uB = u(2:Nx, 1:Ny-1);
aA = S.au(2:Nx, 2:Ny); aB = S.au(2:Nx, 1:Ny-1);
vR = v(2:Nx, 2:Ny);   vL = v(1:Nx-1, 2:Ny);
aR = S.av(2:Nx, 2:Ny); aL = S.av(1:Nx-1, 2:Ny);
uB(~aB & aA) = -uA(~aB & aA);  uA(~aA & aB) = -uB(~aA & aB);
vL(~aL & aR) = -vR(~aL & aR);  vR(~aR & aL) = -vL(~aR & aL);
omega = NaN(Nx+1, Ny+1);
omega(2:Nx, 2:Ny) = (vR - vL)/dx - (uA - uB)/dy;

% nodos en contacto con fluido
Fp = false(Nx+2, Ny+2); Fp(2:end-1, 2:end-1) = F;
nodo_fl = Fp(1:end-1, 1:end-1) | Fp(2:end, 1:end-1) | Fp(1:end-1, 2:end) | Fp(2:end, 2:end);
omega(~nodo_fl) = NaN;
% los nodos del borde x=0 y x=Lx se completan por extrapolacion
omega(1, :) = omega(2, :);  omega(Nx+1, :) = omega(Nx, :);

div = (u(2:end, :) - u(1:end-1, :))/dx + (v(:, 2:end) - v(:, 1:end-1))/dy;

D = struct('uc', uc, 'vc', vc, 'p', pc, 'psi', psi, 'omega', omega, ...
    'nodo_fl', nodo_fl, 'div_max', max(abs(div(F))), ...
    'Q_in', sum(u(1, :))*dy, 'Q_out', sum(u(Nx+1, :))*dy);
end
