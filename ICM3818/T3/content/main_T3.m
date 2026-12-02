clear; clc; close all;

% Params
Nx = 6;
Ny = 6;
h  = 0.1;
dx = h;
dy = h;
Lx = Nx * dx;
Ly = Ny * dy;
rho_0 = 1.0;    % Densidad fase original (C = 0)
rho_R = 2.0;    % Densidad fase referencia (C = 1)
mu_0  = 0.01;   % Viscosidad fase original
mu_R  = 0.02;   % Viscosidad fase referencia
sigma = 10.0;   % Coef de tension superficial
dt    = 0.01;

Nxt = Nx + 2;
Nyt = Ny + 2;
MaxIt = 10000;  % MaxIt para Poisson
tol   = 1e-8;   % Tolerancia de convergencia
beta  = 1.2;    % Factor sobrerelajacion SOR

C_00 = [
    0.0, 0.0, 0.0,  0.0, 0.0, 0.0;
    0.8, 0.7, 0.25, 0.0, 0.0, 0.0;
    1.0, 1.0, 0.7,  0.3, 0.0, 0.0;
    1.0, 1.0, 1.0,  0.6, 0.2, 0.0;
    1.0, 1.0, 1.0,  1.0, 0.6, 0.0;
    1.0, 1.0, 1.0,  1.0, 0.7, 0.0
];

C = zeros(Nx, Ny);
for i = 1:Nx
    for j = 1:Ny
        C(i, j) = C_00(Ny - j + 1, i);
    end
end


%=======
% inciso a)
%=======
plic_a = reconstruccion_PLIC(C, Nx, Ny, dx, dy);

fprintf('Celdas y segmentos rectilineos\n');
fprintf('Celda (i,j) |  C_ij  |    mx   |    my   |    a    |     (xm, ym) |     (x1, y1) |     (x2, y2)\n');
for k = 1:length(plic_a)
    fprintf('   (%d,%d)    |  %4.2f  |  %5.3f  |  %5.3f  |  %5.3f  |  (%5.3f, %5.3f)  |  (%5.3f, %5.3f)  |  (%5.3f, %5.3f)\n', ...
        plic_a(k).i, plic_a(k).j, plic_a(k).C, ...
        plic_a(k).mx, plic_a(k).my, plic_a(k).a_global, ...
        plic_a(k).xm, plic_a(k).ym, ...
        plic_a(k).p1(1), plic_a(k).p1(2), ...
        plic_a(k).p2(1), plic_a(k).p2(2));
end


%=======
% inciso b)
%=======
rho = zeros(Nxt, Nyt);
mu  = zeros(Nxt, Nyt);
for i = 2:Nx+1
    for j = 2:Ny+1
        c_val = C(i-1, j-1);
        rho(i,j) = rho_R * c_val + rho_0 * (1.0 - c_val);
        mu(i,j)  = 1.0 / (c_val / mu_R + (1.0 - c_val) / mu_0);
    end
end

rho(1,:) = rho(2,:); rho(Nxt,:) = rho(Nx+1,:);
rho(:,1) = rho(:,2); rho(:,Nyt) = rho(:,Ny+1);
mu(1,:)  = mu(2,:);  mu(Nxt,:)  = mu(Nx+1,:);
mu(:,1)  = mu(:,2);  mu(:,Nyt)  = mu(:,Ny+1);

u  = zeros(Nx+1, Ny+2);
v  = zeros(Nx+2, Ny+1);
ut = zeros(Nx+1, Ny+2);
vt = zeros(Nx+2, Ny+1);
P  = zeros(Nxt, Nyt);

% Condiciones pulentas de borde
u_oeste = [0.3, 0.3, 0.2, 0.2, 0.1, 0.1];
v_sur   = [0.3, 0.3, 0.2, 0.2, 0.1, 0.1];
u(1, 2:Ny+1) = u_oeste;
v(2:Nx+1, 1) = v_sur;
u(Nx+1, 2:Ny+1) = u(Nx, 2:Ny+1);
v(2:Nx+1, Ny+1) = v(2:Nx+1, Ny);
u(1, 1)     = u(1, 2);
v(1, 1)     = v(2, 1);
u(1, Ny+2)  = u(1, Ny+1);
v(Nx+2, 1)  = v(Nx+1, 1);

% --- Paso 1: Predicción de velocidad intermedia u* y v* (Clases 17 y 18) ---
ut = u;
vt = v;
for i = 2:Nx
    for j = 2:Ny+1
        rho_face = 0.5 * (rho(i+1,j) + rho(i,j));
        
        u_e = 0.5 * (u(i+1,j) + u(i,j));
        u_w = 0.5 * (u(i,j)   + u(i-1,j));
        u_n = 0.5 * (u(i,j+1) + u(i,j));
        u_s = 0.5 * (u(i,j)   + u(i,j-1));
        v_n = 0.5 * (v(i+1,j)   + v(i,j));
        v_s = 0.5 * (v(i+1,j-1) + v(i,j-1));
        Ax = (u_e^2 - u_w^2)/dx + (u_n*v_n - u_s*v_s)/dy;
        
        % Tensor de esfuerzos viscosos
        mu_ne = 4.0 / (1/mu(i,j) + 1/mu(i+1,j) + 1/mu(i,j+1) + 1/mu(i+1,j+1));
        mu_se = 4.0 / (1/mu(i,j) + 1/mu(i+1,j) + 1/mu(i,j-1) + 1/mu(i+1,j-1));
        
        Txx_e = 2.0 * mu(i+1,j) * (u(i+1,j) - u(i,j)) / dx;
        Txx_w = 2.0 * mu(i,j)   * (u(i,j)   - u(i-1,j)) / dx;
        Txy_n = mu_ne * ((u(i,j+1) - u(i,j))/dy + (v(i+1,j)   - v(i,j))/dx);
        Txy_s = mu_se * ((u(i,j) - u(i,j-1))/dy + (v(i+1,j-1) - v(i,j-1))/dx);
        
        Dx = (Txx_e - Txx_w)/dx + (Txy_n - Txy_s)/dy;
        ut(i,j) = u(i,j) + dt * (-Ax + Dx / rho_face);
    end
end

for i = 2:Nx+1
    for j = 2:Ny
        rho_face = 0.5 * (rho(i,j+1) + rho(i,j));
        
        u_e = 0.5 * (u(i,j+1)   + u(i,j));
        u_w = 0.5 * (u(i-1,j+1) + u(i-1,j));
        v_e = 0.5 * (v(i+1,j)   + v(i,j));
        v_w = 0.5 * (v(i,j)     + v(i-1,j));
        v_n = 0.5 * (v(i,j+1)   + v(i,j));
        v_s = 0.5 * (v(i,j)     + v(i,j-1));
        Ay = (u_e*v_e - u_w*v_w)/dx + (v_n^2 - v_s^2)/dy;
        
        mu_ne = 4.0 / (1/mu(i,j) + 1/mu(i+1,j) + 1/mu(i,j+1) + 1/mu(i+1,j+1));
        mu_nw = 4.0 / (1/mu(i,j) + 1/mu(i-1,j) + 1/mu(i,j+1) + 1/mu(i-1,j+1));
        
        Txy_e = mu_ne * ((u(i,j+1)   - u(i,j))/dy   + (v(i+1,j) - v(i,j))/dx);
        Txy_w = mu_nw * ((u(i-1,j+1) - u(i-1,j))/dy + (v(i,j)   - v(i-1,j))/dx);
        Tyy_n = 2.0 * mu(i,j+1) * (v(i,j+1) - v(i,j)) / dy;
        Tyy_s = 2.0 * mu(i,j)   * (v(i,j)   - v(i,j-1)) / dy;
        
        Dy = (Txy_e - Txy_w)/dx + (Tyy_n - Tyy_s)/dy;
        vt(i,j) = v(i,j) + dt * (-Ay + Dy / rho_face);
    end
end

ut(Nx+1, 2:Ny+1) = ut(Nx, 2:Ny+1);
vt(2:Nx+1, Ny+1) = vt(2:Nx+1, Ny);

% --- Paso 2: Ecuación de Poisson de densidad variable para P (SOR) ---
for it = 1:MaxIt
    P_old = P;
    P(1, :)     = P(2, :);
    P(:, 1)     = P(:, 2);
    P(Nxt, :)   = 0.0;
    P(:, Nyt)   = 0.0;
    
    for i = 2:Nx+1
        for j = 2:Ny+1
            aE = 1.0 / (dx^2 * 0.5 * (rho(i+1,j) + rho(i,j)));
            aW = 1.0 / (dx^2 * 0.5 * (rho(i,j)   + rho(i-1,j)));
            aN = 1.0 / (dy^2 * 0.5 * (rho(i,j+1) + rho(i,j)));
            aS = 1.0 / (dy^2 * 0.5 * (rho(i,j)   + rho(i,j-1)));
            
            div_ut = (ut(i,j) - ut(i-1,j))/dx + (vt(i,j) - vt(i,j-1))/dy;
            rhs = div_ut / dt;
            
            P_GS = (aE*P(i+1,j) + aW*P(i-1,j) + aN*P(i,j+1) + aS*P(i,j-1) - rhs) ...
                   / (aE + aW + aN + aS);
            P(i,j) = (1.0 - beta)*P(i,j) + beta*P_GS;
        end
    end
    
    err_P = max(abs(P(2:Nx+1, 2:Ny+1) - P_old(2:Nx+1, 2:Ny+1)), [], 'all');
    if err_P <= tol
        break;
    end
end

fprintf('\nPoisson de presión converge en %d iters (err = %.2e)\n', it, err_P);

% --- Paso 3: Corrección de velocidad u^(n+1) y v^(n+1) ---
u_new = ut;
v_new = vt;
for i = 2:Nx+1
    for j = 2:Ny+1
        rho_face = 0.5 * (rho(i+1,j) + rho(i,j));
        u_new(i,j) = ut(i,j) - (dt / (rho_face * dx)) * (P(i+1,j) - P(i,j));
    end
end
for i = 2:Nx+1
    for j = 2:Ny+1
        rho_face = 0.5 * (rho(i,j+1) + rho(i,j));
        v_new(i,j) = vt(i,j) - (dt / (rho_face * dy)) * (P(i,j+1) - P(i,j));
    end
end

v_new(1, 2:Ny+1)   = v_new(2, 2:Ny+1);
u_new(2:Nx+1, 1)   = u_new(2:Nx+1, 2);
v_new(Nxt, 2:Ny+1) = v_new(Nx+1, 2:Ny+1);
u_new(2:Nx+1, Nyt) = u_new(2:Nx+1, Ny+1);

P_celdas = P;

% Verificacion de conservacion de masa por flujos
Q_in  = sum(u_new(1, 2:Ny+1)) * dy + sum(v_new(2:Nx+1, 1)) * dx;
Q_out = sum(u_new(Nx+1, 2:Ny+1)) * dy + sum(v_new(2:Nx+1, Ny+1)) * dx;
div_u = zeros(Nx, Ny);
for i = 2:Nx+1
    for j = 2:Ny+1
        div_u(i-1, j-1) = (u_new(i, j) - u_new(i-1, j)) / dx + ...
            (v_new(i, j) - v_new(i, j-1)) / dy;
    end
end

fprintf('\nConversacion de masa por flujos en bordes\n');
fprintf('Q_in  = %.6f | Q_out = %.6f | Error = %.2e\n', ...
    Q_in, Q_out, abs(Q_in - Q_out));
fprintf('max |div(u^(n+1))| = %.2e\n\n', max(abs(div_u), [], 'all'));


%=======
% inciso c)
%=======
u_cent = zeros(Nx, Ny);
v_cent = zeros(Nx, Ny);
for i = 1:Nx
    for j = 1:Ny
        u_cent(i,j) = 0.5 * (u_new(i+1, j+1) + u_new(i, j+1));
        v_cent(i,j) = 0.5 * (v_new(i+1, j+1) + v_new(i+1, j));
    end
end

C_ext = zeros(Nxt, Nyt);
C_ext(2:Nx+1, 2:Ny+1) = C;
C_ext(1, :)   = C_ext(2, :);
C_ext(Nxt, :) = C_ext(Nx+1, :);
C_ext(:, 1)   = C_ext(:, 2);
C_ext(:, Nyt) = C_ext(:, Ny+1);

C_new = C;
C_tol = 1e-6;
es_mixta = @(val) (val > C_tol && val < 1.0 - C_tol);
for i = 1:Nx
    for j = 1:Ny
        ii = i + 1;
        jj = j + 1;
        cE = C_ext(ii+1,jj);
        cW = C_ext(ii-1,jj);
        cN = C_ext(ii,jj+1);
        cS = C_ext(ii,jj-1);

        % Las celdas mixtas reciben transferencia de masa desde las llenas
        if es_mixta(C(i,j))
            if es_mixta(cE), cE = C(i,j); end
            if es_mixta(cW), cW = C(i,j); end
            if es_mixta(cN), cN = C(i,j); end
            if es_mixta(cS), cS = C(i,j); end
        
        % Las celdas llenas transfieren masa hacia las mixtas
        elseif ~es_mixta(C(i,j))
            if ~es_mixta(cE), cE = C(i,j); end
            if ~es_mixta(cW), cW = C(i,j); end
            if ~es_mixta(cN), cN = C(i,j); end
            if ~es_mixta(cS), cS = C(i,j); end
        end

        dCdx = (cE - cW) / (2*dx);
        dCdy = (cN - cS) / (2*dy);
        C_val = C(i,j) - dt * (u_cent(i,j)*dCdx + v_cent(i,j)*dCdy);
        C_new(i,j) = min(1.0, max(0.0, C_val));
    end
end

plic_c = reconstruccion_PLIC(C_new, Nx, Ny, dx, dy);
fprintf('Celdas y segmentos rectilineos en t + Delta t\n');
fprintf('Celda (i,j) |  C_ij  |    mx   |    my   |    a    |     (xm, ym)\n');
for k = 1:length(plic_c)
    fprintf('   (%d,%d)    |  %4.2f  |  %5.3f  |  %5.3f  |  %5.3f  |  (%5.3f, %5.3f)\n', ...
        plic_c(k).i, plic_c(k).j, plic_c(k).C, ...
        plic_c(k).mx, plic_c(k).my, plic_c(k).a_global, ...
        plic_c(k).xm, plic_c(k).ym);
end
fprintf('\n');


%=======
% inciso d)
%=======
Nm = length(plic_a);
xm = zeros(Nm, 1);
ym = zeros(Nm, 1);
for k = 1:Nm
    xm(k) = plic_a(k).xm;
    ym(k) = plic_a(k).ym;
end

x_curva = [];
y_curva = [];
n_sub = 30;
for k = 1:Nm-1
    [p0, p1, p2, p3, u_ini, u_fin] = ventana_cubica(xm, ym, k, Nm);
    u_vec = linspace(u_ini, u_fin, n_sub);
    for m = 1:length(u_vec)
        % Se calculan los polinomios de Legendre g3
        [px, py] = eval_legendre3(p0, p1, p2, p3, u_vec(m));
        x_curva(end+1) = px;
        y_curva(end+1) = py;
    end
end


%=======
% inciso e)
%=======
xf = [];
yf = [];
info_seg = []; % Almacena [tramo k, parámetro u] para derivar en inciso f)

for k = 1:Nm-1
    [p0, p1, p2, p3, u_ini, u_fin] = ventana_cubica(xm, ym, k, Nm);
    if k == 1
        u_eval = [u_ini, u_ini + 1/3, u_ini + 2/3, u_fin];
    else
        u_eval = [u_ini + 1/3, u_ini + 2/3, u_fin];
    end
    for m = 1:length(u_eval)
        % Se calculan los polinomios de Legendre g3
        [px, py] = eval_legendre3(p0, p1, p2, p3, u_eval(m));
        xf(end+1, 1) = px;
        yf(end+1, 1) = py;
        info_seg(end+1, :) = [k, u_eval(m)];
    end
end

Nf = length(xf); % 9 + 8*2 = 25 puntos marcadores

% Interpolación de velocidad desde malla escalonada (ponderación por área, Clase 24)
uf = zeros(Nf, 1);
vf = zeros(Nf, 1);
for l = 1:Nf
    uf(l) = interp_u_staggered(u_new, xf(l), yf(l), Nx, Ny, dx, dy);
    vf(l) = interp_v_staggered(v_new, xf(l), yf(l), Nx, Ny, dx, dy);
end

xf_adv = xf + uf * dt;
yf_adv = yf + vf * dt;


%=======
% inciso f)
%=======
xf_bal = xf_adv;
yf_bal = yf_adv;

for l = 1:Nf
    % Ubicar celda mixta (i,j) que contiene al punto (xf_adv(l), yf_adv(l))
    ic = min(Nx, max(1, floor(xf_adv(l) / dx) + 1));
    jc = min(Ny, max(1, floor(yf_adv(l) / dy) + 1));
    
    % Fuerza de presión por unidad de área (-grad P) en la celda mixta
    %P_ij = P_celdas(ic, jc);
    %P_E  = P_celdas(min(Nx, ic+1), jc);
    %P_N  = P_celdas(ic, min(Ny, jc+1));
    
    ii = ic + 1; jj = jc + 1;
    fP_x = -(P_celdas(ii+1, jj) - P_celdas(ii-1, jj)) / (2*dx);
    fP_y = -(P_celdas(ii, jj+1) - P_celdas(ii, jj-1)) / (2*dy);

    %fP_x = -(P_E - P_ij) / dx;
    %fP_y = -(P_N - P_ij) / dy;
    
    % Vectores tangentes unitarios t1 y t2 mediante derivada del polinomio (Hint + Clase 27)
    k_tramo = info_seg(l, 1);
    u_val   = info_seg(l, 2);
    [p0, p1, p2, p3, u_ini, u_fin] = ventana_cubica(xm, ym, k_tramo, Nm);
    
    du_half = 1/6; % Mitad de sub-segmento entre marcadores refinados
    u1 = max(u_ini, u_val - du_half);
    u2 = min(u_fin, u_val + du_half);
    
    [tx1, ty1] = deriv_legendre3(p0, p1, p2, p3, u1);
    [tx2, ty2] = deriv_legendre3(p0, p1, p2, p3, u2);
    
    t1 = [tx1, ty1] / norm([tx1, ty1]);
    t2 = [tx2, ty2] / norm([tx2, ty2]);
    
    % Longitud de elemento ds_l alrededor del marcador l
    l_prev = max(1, l - 1);
    l_next = min(Nf, l + 1);
    ds_l = 0.5 * (hypot(xf_adv(l) - xf_adv(l_prev), yf_adv(l) - yf_adv(l_prev)) + ...
                  hypot(xf_adv(l_next) - xf_adv(l), yf_adv(l_next) - yf_adv(l)));
    if ds_l < 1e-12, ds_l = h / 3; end
    
    % Fuerza de tensión superficial por unidad de área: sigma*(t2 - t1)/ds_l
    fs_x = sigma * (t2(1) - t1(1)) / (dx * dy);
    fs_y = sigma * (t2(2) - t1(2)) / (dx * dy);
    
    % Desplazamiento resultante del balance de fuerzas en paso dt
    rho_mix = rho_R * C(ic, jc) + rho_0 * (1.0 - C(ic, jc));
    xf_bal(l) = xf_adv(l) + (dt^2 / rho_mix) * (fP_x + fs_x);
    yf_bal(l) = yf_adv(l) + (dt^2 / rho_mix) * (fP_y + fs_y);
end


save('resultados.mat', ...
    'Nx', 'Ny', 'dx', 'dy', 'Lx', 'Ly', ...   % Parámetros de malla y dominio
    'C', 'plic_a', ...                        % Inciso a)
    'P_celdas', 'u_cent', 'v_cent', 'u_new', 'v_new', ...       % Inciso b)
    'C_new', 'plic_c', ...                    % Inciso c)
    'x_curva', 'y_curva', 'xm', 'ym', ...     % Inciso d)
    'xf', 'yf', 'xf_adv', 'yf_adv', ...       % Inciso e)
    'xf_bal', 'yf_bal');                      % Inciso f)
fprintf('\nListo.\n');


%  FUNCIONES

function segs = reconstruccion_PLIC(C, Nx, Ny, dx, dy)
    % Extensión con celdas fantasma Neumann
    Ce = zeros(Nx+2, Ny+2);
    Ce(2:Nx+1, 2:Ny+1) = C;
    Ce(1,:) = Ce(2,:); Ce(Nx+2,:) = Ce(Nx+1,:);
    Ce(:,1) = Ce(:,2); Ce(:,Ny+2) = Ce(:,Ny+1);
    
    segs = struct([]);
    cnt = 0;
    for j = Ny:-1:1
        for i = 1:Nx
            c_val = C(i, j);
            if c_val > 1e-6 && c_val < 1.0 - 1e-6
                ii = i + 1;
                jj = j + 1;
                mx_raw = -((Ce(ii+1,jj+1) + 2*Ce(ii+1,jj) + Ce(ii+1,jj-1)) - ...
                           (Ce(ii-1,jj+1) + 2*Ce(ii-1,jj) + Ce(ii-1,jj-1))) / (8*dx);
                my_raw = -((Ce(ii+1,jj+1) + 2*Ce(ii,jj+1) + Ce(ii-1,jj+1)) - ...
                           (Ce(ii+1,jj-1) + 2*Ce(ii,jj-1) + Ce(ii-1,jj-1))) / (8*dy);
                
                denom = abs(mx_raw) + abs(my_raw);
                mx = mx_raw / denom;
                my = my_raw / denom;
                
                m1 = min(abs(mx), abs(my));
                m2 = max(abs(mx), abs(my));
                A1 = m1 / (2 * m2);
                A  = min(c_val, 1.0 - c_val);
                if A < A1
                    alpha_tilde = sqrt(2 * m1 * m2 * A);
                else
                    alpha_tilde = m2 * A + 0.5 * m1;
                end
                
                if c_val > 0.5
                    alpha_norm = 1.0 - alpha_tilde;
                else
                    alpha_norm = alpha_tilde;
                end
                
                x0 = (i - 1) * dx;
                y0 = (j - 1) * dy;

                alpha_local = dx * alpha_norm;
                if mx < 0
                    alpha_local = alpha_local - abs(mx) * dx;
                end
                if my < 0
                    alpha_local = alpha_local - abs(my) * dy;
                end
                a_global = mx*x0 + my*y0 + alpha_local;

                pts = [];
                if abs(my) > 1e-12
                    yL = (a_global - mx*x0) / my;
                    if yL >= y0 - 1e-9 && yL <= y0 + dy + 1e-9, pts(end+1,:) = [x0, yL]; end %#ok<AGROW>
                    yR = (a_global - mx*(x0+dx)) / my;
                    if yR >= y0 - 1e-9 && yR <= y0 + dy + 1e-9, pts(end+1,:) = [x0+dx, yR]; end %#ok<AGROW>
                end
                if abs(mx) > 1e-12
                    xB = (a_global - my*y0) / mx;
                    if xB > x0 + 1e-9 && xB < x0 + dx - 1e-9, pts(end+1,:) = [xB, y0]; end %#ok<AGROW>
                    xT = (a_global - my*(y0+dy)) / mx;
                    if xT > x0 + 1e-9 && xT < x0 + dx - 1e-9, pts(end+1,:) = [xT, y0+dy]; end %#ok<AGROW>
                end
                
                cnt = cnt + 1;
                segs(cnt).i = i;
                segs(cnt).j = j;
                segs(cnt).C = c_val;
                segs(cnt).mx = mx;
                segs(cnt).my = my;
                segs(cnt).a_global = a_global;
                segs(cnt).p1 = pts(1, :);
                segs(cnt).p2 = pts(2, :);
                segs(cnt).xm = 0.5 * (pts(1,1) + pts(2,1));
                segs(cnt).ym = 0.5 * (pts(1,2) + pts(2,2));
            end
        end
    end
end

function [p0, p1, p2, p3, u_ini, u_fin] = ventana_cubica(xm, ym, k, Nm)
    if k == 1
        idx = [1, 2, 3, 4]; u_ini = 0.0; u_fin = 1.0;
    elseif k == Nm - 1
        idx = [Nm-3, Nm-2, Nm-1, Nm]; u_ini = 2.0; u_fin = 3.0;
    else
        idx = [k-1, k, k+1, k+2]; u_ini = 1.0; u_fin = 2.0;
    end
    p0 = [xm(idx(1)), ym(idx(1))];
    p1 = [xm(idx(2)), ym(idx(2))];
    p2 = [xm(idx(3)), ym(idx(3))];
    p3 = [xm(idx(4)), ym(idx(4))];
end


function [px, py] = eval_legendre3(p0, p1, p2, p3, u)
    L0 = -(1/6)*(u-1)*(u-2)*(u-3);
    L1 =  (1/2)*u*(u-2)*(u-3);
    L2 = -(1/2)*u*(u-1)*(u-3);
    L3 =  (1/6)*u*(u-1)*(u-2);
    px = L0*p0(1) + L1*p1(1) + L2*p2(1) + L3*p3(1);
    py = L0*p0(2) + L1*p1(2) + L2*p2(2) + L3*p3(2);
end


function [tx, ty] = deriv_legendre3(p0, p1, p2, p3, u)
    dL0 = -(3*u^2 - 12*u + 11) / 6;
    dL1 =  (3*u^2 - 10*u + 6)  / 2;
    dL2 = -(3*u^2 - 8*u  + 3)  / 2;
    dL3 =  (3*u^2 - 6*u  + 2)  / 6;
    tx = dL0*p0(1) + dL1*p1(1) + dL2*p2(1) + dL3*p3(1);
    ty = dL0*p0(2) + dL1*p1(2) + dL2*p2(2) + dL3*p3(2);
end


% Ponderaciones por Arae
function u_val = interp_u_staggered(u_grid, xp, yp, Nx, Ny, dx, dy)
    xu = (0:Nx) * dx;
    yu = ((1:Ny+2) - 1.5) * dy;
    u_val = interp2(yu, xu, u_grid, yp, xp, 'linear');
end


function v_val = interp_v_staggered(v_grid, xp, yp, Nx, Ny, dx, dy)
    xv = ((1:Nx+2) - 1.5) * dx;
    yv = (0:Ny) * dy;
    v_val = interp2(yv, xv, v_grid, yp, xp, 'linear');
end
