function c = viridis_mapa(n, tope)
% VIRIDIS_MAPA  Paleta viridis (MATLAB no la trae incorporada).
%   c = viridis_mapa(n)        n colores (por defecto 256)
%   c = viridis_mapa(n, tope)  usa solo la fraccion [0, tope] de la paleta
%                              (p.ej. 0.9 evita el amarillo claro en lineas sobre blanco)
if nargin < 1 || isempty(n), n = 256; end
if nargin < 2 || isempty(tope), tope = 1; end
base = [0.2670 0.0049 0.3294; 0.2823 0.0950 0.4173; 0.2788 0.1755 0.4834;
        0.2590 0.2515 0.5247; 0.2297 0.3224 0.5457; 0.1994 0.3876 0.5546;
        0.1727 0.4488 0.5579; 0.1490 0.5081 0.5573; 0.1276 0.5669 0.5506;
        0.1206 0.6258 0.5335; 0.1579 0.6838 0.5017; 0.2461 0.7389 0.4520;
        0.3692 0.7889 0.3829; 0.5160 0.8312 0.2943; 0.6785 0.8637 0.1895;
        0.8456 0.8873 0.0997; 0.9932 0.9062 0.1439];
s = linspace(0, 1, size(base, 1));
c = interp1(s, base, linspace(0, tope, n));
end
