function [F, rect, xc_alv, yc_alv] = geometria_elastica(G0, eta_sup, eta_inf, r_act)
% GEOMETRIA_ELASTICA  Mascara de fluido para paredes deformadas.
%
%   [F, rect, xc_alv, yc_alv] = geometria_elastica(G0, eta_sup, eta_inf, r_act)
%
%   G0      : geometria de referencia (geometria_bronquiolo)
%   eta_sup : 1 x Nx, desplazamiento normal (hacia afuera) de la pared superior
%             del canal en cada columna de celdas [m]
%   eta_inf : 1 x Nx, idem pared inferior (positivo = hacia abajo, afuera) [m]
%   r_act   : radio actual del alveolo [m]
%
%   El alveolo va unido a la pared superior: su centro sube y baja con
%   eta_sup(x_c) y conserva el mismo solapamiento s con el canal.
[Xc, Yc] = ndgrid(G0.xc, G0.yc);
ysup = G0.y_sup + eta_sup(:);            % Nx x 1
yinf = G0.y_inf - eta_inf(:);
rect = (Yc >= yinf) & (Yc <= ysup);
[~, ic] = min(abs(G0.xc - G0.x_c));
xc_alv = G0.x_c;
yc_alv = G0.y_sup + eta_sup(ic) + r_act - G0.solapamiento;
circ = (Xc - xc_alv).^2 + (Yc - yc_alv).^2 <= r_act^2;
F = rect | circ;
end
