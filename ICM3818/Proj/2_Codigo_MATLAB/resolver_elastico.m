function S = resolver_elastico(G0, P)
% RESOLVER_ELASTICO  Chorin en malla MAC con paredes elasticas (acople fluido-estructura).
%
%   S = resolver_elastico(G0, P)
%
%   Fluido: igual que resolver_chorin (proyeccion de Chorin, malla escalonada,
%   celdas solidas bloqueadas). Lo nuevo es que las paredes se deforman con la
%   presion del aire:
%
%   Paredes del canal (modelo de Winkler con relajacion viscoelastica):
%       tau * d(eta)/dt + eta = phi(x) * (pbar(x) - p_ext) / k_canal
%     eta(x,t) : desplazamiento normal hacia afuera de la pared (sup. e inf.)
%     pbar(x)  : presion media de la seccion del canal en x
%     phi(x)   : sin(pi x / Lx), empotra las paredes en la entrada y la salida
%
%   Alveolo (membrana que se expande radialmente):
%       tau * dr/dt + (r - r0) = (palv - p_ext) / k_alv
%     palv : presion media dentro del alveolo; su centro sigue a la pared superior.
%
%   Acople (particionado, explicito): en cada paso se integran las ecuaciones de
%   pared con la presion del paso anterior, se reclasifican las celdas
%   (fluido/solido) y en las caras fluido-solido se impone la VELOCIDAD DE LA
%   PARED (condicion cinematica), de modo que una pared que se expande aspira
%   aire. La matriz de Poisson se rearma y factoriza solo si cambia la mascara.
%
%   Parametros adicionales a los de resolver_chorin:
%     P.k_canal, P.k_alv  rigideces [Pa/m]
%     P.tau               tiempo de relajacion de la pared [s]
%     P.p_ext             presion exterior (tejido) [Pa], por defecto 0
%     P.tau_p             (opcional) filtro temporal de la presion que ve la pared [s]
%     P.t_rampa           (opcional) rampa de arranque de V0 en caso estacionario [s]
%
%   Notas numericas: el metodo de Chorin produce picos de presion de un solo paso
%   (arranque impulsivo, celdas que cambian de solido a fluido). Para que la pared
%   responda a la presion fisica y no a esos picos, la pared ve una presion
%   filtrada en el tiempo (tau_p), y el desplazamiento de equilibrio se satura
%   en 0.5R (canal) y 0.4r (alveolo).

Nx = G0.Nx; Ny = G0.Ny; dx = G0.dx; dy = G0.dy;
rho = P.rho; nu = P.nu; V0 = P.V0;
if ~isfield(P, 'p_ext'), P.p_ext = 0; end
if ~isfield(P, 'tau_p'), P.tau_p = 0.01; end
if ~isfield(P, 't_rampa'), P.t_rampa = 0.05; end
transiente = isfield(P, 'V0_fun') && ~isempty(P.V0_fun);
if isfield(P, 't_guardar'), t_guardar = P.t_guardar; else, t_guardar = []; end

% ------------------------------------------------------ estado de la pared
phi = sin(pi*G0.xc/G0.Lx);               % empotramiento en x = 0 y x = Lx
eta_sup = zeros(1, Nx); eta_inf = zeros(1, Nx);
r0 = G0.r; r = r0;
[~, ic] = min(abs(G0.xc - G0.x_c));
nk = 5; kern = ones(1, nk)/nk;           % suavizado de pbar(x)

[F, rect, xa, ya] = geometria_elastica(G0, eta_sup, eta_inf, r);
M = preparar_mascaras(F, dx, dy);
n_refact = 1;

% coordenadas de caras
[XU, YU] = ndgrid((0:Nx)*dx, ((1:Ny) - 0.5)*dy);
[XV, YV] = ndgrid(((1:Nx) - 0.5)*dx, (0:Ny)*dy);

u = zeros(Nx+1, Ny); v = zeros(Nx, Ny+1); p = zeros(Nx, Ny);
pbar_f = zeros(1, Nx); palv_f = 0;         % presiones filtradas que ve la pared
h = min(dx, dy);
T_ref = 2*G0.R/V0;
t = 0; n = 0; k_snap = 1;
snaps = struct('t', {}, 'V0', {}, 'u', {}, 'v', {}, 'p', {}, 'fluido', {}, 'rect', {}, ...
               'eta_sup', {}, 'r', {});
hist = zeros(0, 4);                        % [t, V0, eta_sup(x_c medio), r]
V0t = V0;

while t < P.t_max
    n = n + 1;
    if transiente, V0t = P.V0_fun(t); else, V0t = V0*rampa(t, P.t_rampa); end
    umax = max(max(abs(u(:))), abs(V0t));  vmax = max(abs(v(:)));
    dt = P.seguridad/(umax/dx + vmax/dy + 2*nu*(1/dx^2 + 1/dy^2));
    dt = min(dt, 0.05*P.tau);
    if k_snap <= numel(t_guardar)
        dt = min(dt, max(t_guardar(k_snap) - t, 1e-12));
    end
    if transiente, V0t = P.V0_fun(t + dt); else, V0t = V0*rampa(t + dt, P.t_rampa); end
    Umax = max(umax, vmax);
    gam = min(1, 1.2*Umax*dt/h);

    % =========================== 1) dinamica de las paredes (presion de t^n)
    nc = sum(rect & F, 2)';                         % celdas de canal por columna
    pbar = sum(p.*(rect & F), 2)'./max(nc, 1);
    pbar = conv([pbar(1)*ones(1, 2), pbar, pbar(end)*ones(1, 2)], kern, 'valid');
    alv = F & ~rect;
    if any(alv(:)), palv = mean(p(alv)); else, palv = P.p_ext; end
    a = dt/P.tau_p;
    pbar_f = pbar_f + a*(pbar - pbar_f);
    palv_f = palv_f + a*(palv - palv_f);
    eta_eq = phi.*(pbar_f - P.p_ext)/P.k_canal;
    eta_eq = max(min(eta_eq, 0.5*G0.R), -0.5*G0.R);
    deta = (eta_eq - eta_sup)/P.tau;                 % misma ley arriba y abajo
    eta_sup = eta_sup + dt*deta;
    eta_sup = max(eta_sup, -0.6*G0.R);              % evita el colapso del canal
    eta_inf = eta_sup;
    r_eq = r0 + max(min((palv_f - P.p_ext)/P.k_alv, 0.4*r0), -0.4*r0);
    dr = (r_eq - r)/P.tau;
    r = max(r + dt*dr, 0.5*r0);
    dyc = deta(ic) + dr;                             % velocidad vertical del centro

    % =========================== 2) nueva mascara (si cambio, refactorizar)
    [Fn, rect, xa, ya] = geometria_elastica(G0, eta_sup, eta_inf, r);
    if any(Fn(:) ~= F(:))
        F = Fn;
        M = preparar_mascaras(F, dx, dy);
        n_refact = n_refact + 1;
        u(~(M.au | M.bu)) = 0; u(1, :) = 0; u(Nx+1, :) = u(Nx+1, :).*M.salida;
        v(~(M.av | M.bv)) = 0;
        p(~F) = 0;
    end

    % =========================== 3) velocidad de la pared en caras fluido-solido
    ysup_u = G0.y_sup + interp1(G0.xc, eta_sup, XU(:, 1), 'linear', 'extrap');   % (Nx+1) x 1
    ysup_v = G0.y_sup + eta_sup(:);                                              % Nx x 1
    % caras del alveolo: sobre la pared superior del canal
    alv_u = YU > ysup_u + 0.75*dy;
    alv_v = YV > ysup_v + 0.75*dy;
    du_ = XU - xa; dv_ = YU - ya; ru = max(hypot(du_, dv_), eps);
    uw = zeros(Nx+1, Ny);
    uw(alv_u) = dr*du_(alv_u)./ru(alv_u);
    dvx = XV - xa; dvy = YV - ya; rv = max(hypot(dvx, dvy), eps);
    vw = zeros(Nx, Ny+1);
    sup = ~alv_v & (YV >= G0.y_canal);  inf_ = YV < G0.y_canal;
    Dsup = repmat(deta(:), 1, Ny+1);
    vw(sup) = Dsup(sup);                     % pared superior: v = +d(eta)/dt
    vw(inf_) = -Dsup(inf_);                  % pared inferior: v = -d(eta)/dt
    vw(alv_v) = dr*dvy(alv_v)./rv(alv_v) + dyc;

    % =========================== 4) paso de Chorin (igual que resolver_chorin)
    u(1, :) = V0t*M.entrada;
    uE = [u(2:end, :); u(end, :)];
    uW = [u(1, :); u(1:end-1, :)];
    uN = [u(:, 2:end), zeros(Nx+1, 1)];  uN(~M.uN_act) = -u(~M.uN_act);
    uS = [zeros(Nx+1, 1), u(:, 1:end-1)]; uS(~M.uS_act) = -u(~M.uS_act);
    vT = 0.5*(v(1:Nx-1, 2:Ny+1) + v(2:Nx, 2:Ny+1));
    vB = 0.5*(v(1:Nx-1, 1:Ny)   + v(2:Nx, 1:Ny));
    I = 2:Nx;
    uc = u(I, :); ue = uE(I, :); uw_ = uW(I, :); un = uN(I, :); us_ = uS(I, :);
    du2dx = ( ((uc+ue)/2).^2 - ((uw_+uc)/2).^2 )/dx ...
          + gam*( abs(uc+ue)/2.*(uc-ue)/2 - abs(uw_+uc)/2.*(uw_-uc)/2 )/dx;
    duvdy = ( vT.*(uc+un)/2 - vB.*(us_+uc)/2 )/dy ...
          + gam*( abs(vT).*(uc-un)/2 - abs(vB).*(us_-uc)/2 )/dy;
    lapu  = (ue - 2*uc + uw_)/dx^2 + (un - 2*uc + us_)/dy^2;
    ustar = u;
    ustar(I, :) = uc + dt*(-du2dx - duvdy + nu*lapu);
    ustar(~M.au & M.interior_u) = 0;
    ustar(M.bu) = uw(M.bu);                  % caras de pared: velocidad de la pared
    ustar(Nx+1, :) = ustar(Nx, :).*M.salida;

    vN = [v(:, 2:end), v(:, end)];
    vS = [v(:, 1), v(:, 1:end-1)];
    vE = [v(2:end, :); v(end, :)];  vE(~M.vE_act) = -v(~M.vE_act);
    vW = [v(1, :); v(1:end-1, :)];  vW(~M.vW_act) = -v(~M.vW_act);
    uR = 0.5*(u(2:Nx+1, 1:Ny-1) + u(2:Nx+1, 2:Ny));
    uL = 0.5*(u(1:Nx,   1:Ny-1) + u(1:Nx,   2:Ny));
    J = 2:Ny;
    vc = v(:, J); vn = vN(:, J); vs = vS(:, J); ve = vE(:, J); vww = vW(:, J);
    dv2dy = ( ((vc+vn)/2).^2 - ((vs+vc)/2).^2 )/dy ...
          + gam*( abs(vc+vn)/2.*(vc-vn)/2 - abs(vs+vc)/2.*(vs-vc)/2 )/dy;
    duvdx = ( uR.*(vc+ve)/2 - uL.*(vww+vc)/2 )/dx ...
          + gam*( abs(uR).*(vc-ve)/2 - abs(uL).*(vww-vc)/2 )/dx;
    lapv  = (ve - 2*vc + vww)/dx^2 + (vn - 2*vc + vs)/dy^2;
    vstar = v;
    vstar(:, J) = vc + dt*(-duvdx - dv2dy + nu*lapv);
    vstar(~M.av) = 0;
    vstar(M.bv) = vw(M.bv);

    div = (ustar(2:end, :) - ustar(1:end-1, :))/dx + (vstar(:, 2:end) - vstar(:, 1:end-1))/dy;
    b = rho/dt*div(F);
    pf = M.Q*(M.Rc\(M.Rc'\(M.Q'*(-b))));
    p = zeros(Nx, Ny);  p(F) = pf;

    u = ustar;
    gpx = (p(2:Nx, :) - p(1:Nx-1, :))/dx;
    u(2:Nx, :) = ustar(2:Nx, :) - dt/rho*gpx.*M.au(2:Nx, :);
    u(Nx+1, :) = (ustar(Nx+1, :) - dt/rho*(0 - p(Nx, :))/(dx/2)).*M.salida;
    v = vstar;
    gpy = (p(:, 2:Ny) - p(:, 1:Ny-1))/dy;
    v(:, 2:Ny) = vstar(:, 2:Ny) - dt/rho*gpy.*M.av(:, 2:Ny);

    t = t + dt;
    if mod(n, 20) == 0
        hist(end+1, :) = [t, V0t, eta_sup(ic), r]; %#ok<AGROW>
    end
    while k_snap <= numel(t_guardar) && t >= t_guardar(k_snap) - 1e-12
        snaps(k_snap) = struct('t', t, 'V0', V0t, 'u', single(u), 'v', single(v), ...
            'p', single(p), 'fluido', F, 'rect', rect & F, 'eta_sup', eta_sup, 'r', r); %#ok<AGROW>
        k_snap = k_snap + 1;
    end
    if P.n_info > 0 && mod(n, P.n_info) == 0
        fprintf('  paso %6d  t = %.4f s  V0 = %+.3f  eta_max = %.3f mm  r = %.3f mm  refact = %d\n', ...
            n, t, V0t, max(abs(eta_sup))*1e3, r*1e3, n_refact);
    end
end

div = (u(2:end, :) - u(1:end-1, :))/dx + (v(:, 2:end) - v(:, 1:end-1))/dy;
S = struct('u', u, 'v', v, 'p', p, 't', t, 'n_pasos', n, 'snaps', snaps, 'hist', hist, ...
    'fluido', F, 'rect', rect & F, 'eta_sup', eta_sup, 'eta_inf', eta_inf, 'r', r, ...
    'au', M.au, 'av', M.av, 'n_refact', n_refact, 'div_max', max(abs(div(F))), 'P', P);
end


function f = rampa(t, tr)
% arranque suave 0 -> 1 en t = tr (polinomio C1)
s = min(max(t/tr, 0), 1);
f = s.^2.*(3 - 2*s);
end


function M = preparar_mascaras(F, dx, dy)
% Caras activas, caras de pared, vecinos fantasma y factorizacion de Poisson.
[Nx, Ny] = size(F);
M.au = false(Nx+1, Ny); M.au(2:Nx, :) = F(1:Nx-1, :) & F(2:Nx, :);
M.av = false(Nx, Ny+1); M.av(:, 2:Ny) = F(:, 1:Ny-1) & F(:, 2:Ny);
M.bu = false(Nx+1, Ny); M.bu(2:Nx, :) = xor(F(1:Nx-1, :), F(2:Nx, :));   % caras fluido-solido
M.bv = false(Nx, Ny+1); M.bv(:, 2:Ny) = xor(F(:, 1:Ny-1), F(:, 2:Ny));
M.interior_u = [false(1, Ny); true(Nx-1, Ny); false(1, Ny)];
M.entrada = F(1, :); M.salida = F(Nx, :);
M.uN_act = [M.au(:, 2:end), false(Nx+1, 1)];
M.uS_act = [false(Nx+1, 1), M.au(:, 1:end-1)];
M.vE_act = [M.av(2:end, :); true(1, Ny+1)];
M.vW_act = [false(1, Ny+1); M.av(1:end-1, :)];
A = matriz_poisson(F, M.salida, dx, dy);
[M.Rc, flag, M.Q] = chol(-A);
if flag ~= 0, error('Matriz de Poisson no definida positiva (region fluida desconectada?).'); end
end


function A = matriz_poisson(F, salida, dx, dy)
[Nx, Ny] = size(F);
idx = zeros(Nx, Ny); nf = nnz(F); idx(F) = 1:nf;
[I, J] = find(F); k = idx(F);
filas = []; cols = []; vals = []; diagv = zeros(nf, 1);
vecinos = {[1 0 dx], [-1 0 dx], [0 1 dy], [0 -1 dy]};
for m = 1:4
    di = vecinos{m}(1); dj = vecinos{m}(2); hh = vecinos{m}(3);
    In = I + di; Jn = J + dj;
    dentro = In >= 1 & In <= Nx & Jn >= 1 & Jn <= Ny;
    ok = false(size(I));
    ok(dentro) = F(sub2ind([Nx Ny], In(dentro), Jn(dentro)));
    kn = zeros(size(I)); kn(ok) = idx(sub2ind([Nx Ny], In(ok), Jn(ok)));
    filas = [filas; k(ok)]; cols = [cols; kn(ok)]; vals = [vals; ones(nnz(ok), 1)/hh^2]; %#ok<AGROW>
    diagv(ok) = diagv(ok) - 1/hh^2;
    if di == 1
        bs = (I == Nx) & reshape(salida(J), [], 1);
        diagv(bs) = diagv(bs) - 2/dx^2;
    end
end
A = sparse([filas; k], [cols; k], [vals; diagv], nf, nf);
end
