function S = resolver_chorin(G, P)
% RESOLVER_CHORIN  Navier-Stokes 2D incompresible, metodo de proyeccion de Chorin
% en malla escalonada (MAC) con celdas solidas bloqueadas.
%
%   S = resolver_chorin(G, P)
%
%   G : geometria (ver geometria_bronquiolo)
%   P : struct de parametros fisicos/numericos
%       P.rho, P.nu   densidad [kg/m3] y viscosidad cinematica [m2/s]
%       P.V0          velocidad uniforme de entrada [m/s]
%       P.t_max       tiempo fisico maximo [s]
%       P.tol         tolerancia de estado estacionario (adimensional)
%       P.seguridad   factor de seguridad del paso de tiempo (<1)
%       P.n_info      cada cuantos pasos imprimir (0 = nunca)
%       P.u0, P.v0    (opcional) condicion inicial, p.ej. solucion a otro Re
%       P.V0_fun      (opcional) handle @(t) velocidad de entrada variable en el tiempo.
%                     Si existe, la simulacion es transiente: no se detiene por
%                     estado estacionario y P.V0 se usa solo como escala.
%       P.t_guardar   (opcional) instantes en que se guardan snapshots (u, v, p)
%
%   Ubicacion de variables (MAC):
%     p(i,j)  centro de celda i=1..Nx,   j=1..Ny
%     u(i,j)  cara vertical  x=(i-1)dx,  i=1..Nx+1 (u(1,:) entrada, u(Nx+1,:) salida)
%     v(i,j)  cara horizontal y=(j-1)dy, j=1..Ny+1
%
%   Condiciones de borde:
%     entrada (x=0)   : u = V0, v = 0 (Neumann para p)
%     salida  (x=Lx)  : p = 0 (Dirichlet en la cara), du/dx = 0, dv/dx = 0
%     solidos         : u = v = 0 (no deslizamiento con celdas fantasma),
%                       dp/dn = 0 (las celdas solidas no entran a la ecuacion de Poisson)
%
%   Un paso de Chorin:
%     1) u* = u^n + dt*( -(u.grad)u + nu*lap(u) )          (explicito)
%     2) lap(p) = rho/dt * div(u*)       solo en celdas fluido
%     3) u^{n+1} = u* - dt/rho * grad(p)

Nx = G.Nx; Ny = G.Ny; dx = G.dx; dy = G.dy; F = G.fluido;
rho = P.rho; nu = P.nu; V0 = P.V0;

% ---------------------------------------------------------------- mascaras
% cara u activa: ambas celdas vecinas son fluido
au = false(Nx+1, Ny);
au(2:Nx, :) = F(1:Nx-1, :) & F(2:Nx, :);
entrada = F(1, :);          % filas fluidas en x = 0
salida  = F(Nx, :);         % filas fluidas en x = Lx
% cara v activa
av = false(Nx, Ny+1);
av(:, 2:Ny) = F(:, 1:Ny-1) & F(:, 2:Ny);

% vecinos tangenciales: si el vecino es inactivo hay una pared entre ambos
% -> valor fantasma = -valor central (velocidad nula sobre la pared).
uN_act = [au(:, 2:end), false(Nx+1, 1)];
uS_act = [false(Nx+1, 1), au(:, 1:end-1)];
vE_act = [av(2:end, :); true(1, Ny+1)];     % salida: dv/dx = 0 (no es pared)
vW_act = [false(1, Ny+1); av(1:end-1, :)];  % entrada: v = 0 -> fantasma

% ----------------------------------------------- matriz de Poisson (una vez)
[A, idx] = matriz_poisson(F, salida, dx, dy);
M = -A;                                  % simetrica definida positiva
[Rc, flag, Q] = chol(M);
if flag ~= 0, error('La matriz de Poisson no es definida positiva.'); end

% ------------------------------------------------------- condicion inicial
u = zeros(Nx+1, Ny);  v = zeros(Nx, Ny+1);  p = zeros(Nx, Ny);
if isfield(P, 'u0') && ~isempty(P.u0)      % continuar desde una solucion previa
    u = P.u0; v = P.v0;
end
u(1, entrada) = V0;

h = min(dx, dy);
T_ref = 2*G.R/V0;                         % tiempo convectivo del canal
t = 0; n = 0;
hist_t = []; hist_res = [];
transiente = isfield(P, 'V0_fun') && ~isempty(P.V0_fun);
if isfield(P, 't_guardar'), t_guardar = P.t_guardar; else, t_guardar = []; end
snaps = struct('t', {}, 'V0', {}, 'u', {}, 'v', {}, 'p', {});
k_snap = 1;
V0t = V0;

while t < P.t_max
    n = n + 1;
    % paso de tiempo: condicion combinada adveccion + difusion del esquema explicito
    %   dt*( |u|/dx + |v|/dy + 2*nu*(1/dx^2 + 1/dy^2) ) <= 1
    if transiente, V0t = P.V0_fun(t); end
    umax = max(max(abs(u(:))), abs(V0t));  vmax = max(abs(v(:)));
    Umax = max(umax, vmax);
    dt = P.seguridad/(umax/dx + vmax/dy + 2*nu*(1/dx^2 + 1/dy^2));
    if k_snap <= numel(t_guardar)               % aterrizar exacto en el proximo snapshot
        dt = min(dt, max(t_guardar(k_snap) - t, 1e-12));
    end
    if transiente, V0t = P.V0_fun(t + dt); end  % entrada evaluada en t^{n+1}
    gam = min(1, 1.2*Umax*dt/h);          % peso upwind (donor-cell, Griebel et al.)

    % ---- valor de entrada (la cara de salida conserva su valor corregido)
    u(1, :) = V0t*entrada;

    % ---- vecinos de u (con fantasmas)
    uE = [u(2:end, :); u(end, :)];
    uW = [u(1, :); u(1:end-1, :)];
    uN = [u(:, 2:end), zeros(Nx+1, 1)];  uN(~uN_act) = -u(~uN_act);
    uS = [zeros(Nx+1, 1), u(:, 1:end-1)]; uS(~uS_act) = -u(~uS_act);
    % v interpolado arriba/abajo de cada cara u interior (i = 2..Nx)
    vT = 0.5*(v(1:Nx-1, 2:Ny+1) + v(2:Nx, 2:Ny+1));
    vB = 0.5*(v(1:Nx-1, 1:Ny)   + v(2:Nx, 1:Ny));

    I = 2:Nx;
    uc = u(I, :);
    ue = uE(I, :); uw = uW(I, :); un = uN(I, :); us_ = uS(I, :);
    du2dx = ( ((uc+ue)/2).^2 - ((uw+uc)/2).^2 )/dx ...
          + gam*( abs(uc+ue)/2.*(uc-ue)/2 - abs(uw+uc)/2.*(uw-uc)/2 )/dx;
    duvdy = ( vT.*(uc+un)/2 - vB.*(us_+uc)/2 )/dy ...
          + gam*( abs(vT).*(uc-un)/2 - abs(vB).*(us_-uc)/2 )/dy;
    lapu  = (ue - 2*uc + uw)/dx^2 + (un - 2*uc + us_)/dy^2;

    ustar = u;
    ustar(I, :) = uc + dt*(-du2dx - duvdy + nu*lapu);
    ustar(~au & [false(1,Ny); true(Nx-1,Ny); false(1,Ny)]) = 0;  % caras solidas
    ustar(Nx+1, :) = ustar(Nx, :).*salida;

    % ---- vecinos de v
    vN = [v(:, 2:end), v(:, end)];
    vS = [v(:, 1), v(:, 1:end-1)];
    vE = [v(2:end, :); v(end, :)];  vE(~vE_act) = -v(~vE_act);
    vW = [v(1, :); v(1:end-1, :)];  vW(~vW_act) = -v(~vW_act);
    % u interpolado a derecha/izquierda de cada cara v interior (j = 2..Ny)
    uR = 0.5*(u(2:Nx+1, 1:Ny-1) + u(2:Nx+1, 2:Ny));
    uL = 0.5*(u(1:Nx,   1:Ny-1) + u(1:Nx,   2:Ny));

    J = 2:Ny;
    vc = v(:, J);
    vn = vN(:, J); vs = vS(:, J); ve = vE(:, J); vw = vW(:, J);
    dv2dy = ( ((vc+vn)/2).^2 - ((vs+vc)/2).^2 )/dy ...
          + gam*( abs(vc+vn)/2.*(vc-vn)/2 - abs(vs+vc)/2.*(vs-vc)/2 )/dy;
    duvdx = ( uR.*(vc+ve)/2 - uL.*(vw+vc)/2 )/dx ...
          + gam*( abs(uR).*(vc-ve)/2 - abs(uL).*(vw-vc)/2 )/dx;
    lapv  = (ve - 2*vc + vw)/dx^2 + (vn - 2*vc + vs)/dy^2;

    vstar = v;
    vstar(:, J) = vc + dt*(-duvdx - dv2dy + nu*lapv);
    vstar(~av) = 0;

    % ---- ecuacion de Poisson para la presion (solo celdas fluido)
    div = (ustar(2:end, :) - ustar(1:end-1, :))/dx + (vstar(:, 2:end) - vstar(:, 1:end-1))/dy;
    b = rho/dt*div(F);
    pf = Q*(Rc\(Rc'\(Q'*(-b))));
    p = zeros(Nx, Ny);  p(F) = pf;

    % ---- correccion (proyeccion)
    uold = u; vold = v;
    u = ustar;
    gpx = (p(2:Nx, :) - p(1:Nx-1, :))/dx;
    u(2:Nx, :) = ustar(2:Nx, :) - dt/rho*gpx.*au(2:Nx, :);
    u(Nx+1, :) = (ustar(Nx+1, :) - dt/rho*(0 - p(Nx, :))/(dx/2)).*salida;
    v = vstar;
    gpy = (p(:, 2:Ny) - p(:, 1:Ny-1))/dy;
    v(:, 2:Ny) = vstar(:, 2:Ny) - dt/rho*gpy.*av(:, 2:Ny);

    t = t + dt;

    % ---- residuo de estado estacionario: |du/dt| * T_ref / V0
    res = max(max(abs(u(:) - uold(:))), max(abs(v(:) - vold(:))))/dt*T_ref/V0;
    if mod(n, 20) == 0
        hist_t(end+1) = t; hist_res(end+1) = res; %#ok<AGROW>
    end
    if P.n_info > 0 && mod(n, P.n_info) == 0
        fprintf('  paso %6d  t = %.4f s  dt = %.2e s  residuo = %.2e\n', n, t, dt, res);
    end
    while k_snap <= numel(t_guardar) && t >= t_guardar(k_snap) - 1e-12
        snaps(k_snap) = struct('t', t, 'V0', V0t, 'u', single(u), 'v', single(v), 'p', single(p)); %#ok<AGROW>
        k_snap = k_snap + 1;
    end
    if ~transiente && res < P.tol && t > 2*T_ref
        break;
    end
end

if P.n_info > 0
    fprintf('  fin: %d pasos, t = %.4f s, residuo = %.2e\n', n, t, res);
end

S = struct('u', u, 'v', v, 'p', p, 't', t, 'n_pasos', n, 'residuo', res, ...
    'hist_t', hist_t, 'hist_res', hist_res, 'au', au, 'av', av, ...
    'entrada', entrada, 'salida', salida, 'P', P, 'snaps', snaps);
end


function [A, idx] = matriz_poisson(F, salida, dx, dy)
% Laplaciano de 5 puntos solo sobre celdas fluido.
% Cara fluido-solido o de entrada -> Neumann (no aporta).
% Cara de salida -> Dirichlet p = 0 en la cara (fantasma p_g = -p).
[Nx, Ny] = size(F);
idx = zeros(Nx, Ny);
nf = nnz(F);
idx(F) = 1:nf;
[I, J] = find(F);
k = idx(F);
filas = []; cols = []; vals = [];
diagv = zeros(nf, 1);

vecinos = {[1 0 dx], [-1 0 dx], [0 1 dy], [0 -1 dy]};
for m = 1:4
    di = vecinos{m}(1); dj = vecinos{m}(2); hh = vecinos{m}(3);
    In = I + di; Jn = J + dj;
    dentro = In >= 1 & In <= Nx & Jn >= 1 & Jn <= Ny;
    ok = false(size(I));
    ok(dentro) = F(sub2ind([Nx Ny], In(dentro), Jn(dentro)));
    kn = zeros(size(I));
    kn(ok) = idx(sub2ind([Nx Ny], In(ok), Jn(ok)));
    filas = [filas; k(ok)]; cols = [cols; kn(ok)]; vals = [vals; ones(nnz(ok), 1)/hh^2]; %#ok<AGROW>
    diagv(ok) = diagv(ok) - 1/hh^2;
    if di == 1   % borde de salida
        bs = (I == Nx) & salida(J(:))';
        diagv(bs) = diagv(bs) - 2/dx^2;
    end
end
A = sparse([filas; k], [cols; k], [vals; diagv], nf, nf);
end
