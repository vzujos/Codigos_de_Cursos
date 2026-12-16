function M = metricas(G, D, P)
% Metricas escalares para comparar mallas y numeros de Reynolds.
%   psi_v : intensidad del vortice alveolar = (max psi en el alveolo - Q)/Q
%           (vortice horario -> su centro es un maximo de psi; la pared del
%            alveolo y la separatriz tienen psi = Q)
%   xv,yv : posicion del centro del vortice
%   dp    : caida de presion entre x = 2 mm y la salida (promedio en la seccion)
%   dp_an : misma caida para Poiseuille plano sin cavidad: 12*mu*V0*L/(2R)^2
[XN, YN] = ndgrid(G.xn, G.yn);
Q = D.Q_in;
enAlv = D.nodo_fl & YN > G.y_sup + G.dy/2;
ps = D.psi; ps(~enAlv) = -Inf;
[pmax, k] = max(ps(:));
M.psi_v = (pmax - Q)/Q;
M.xv = XN(k); M.yv = YN(k);
x0 = 2e-3;
[~, i0] = min(abs(G.xc - x0));
M.dp = mean(D.p(i0, G.rect(i0, :)));
mu = P.rho*P.nu;
M.dp_an = 12*mu*P.V0*(G.Lx - G.xc(i0))/(2*G.R)^2;
end
