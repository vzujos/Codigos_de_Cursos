load('resultados.mat');
folder = 'fotos';

set(groot, 'defaultLineLineWidth', 1.0);
set(groot, 'defaultLineMarkerSize', 3);


% Grafico a)
[fig1, ax1] = crear_figura([100 100 550 500]);
dibujar_malla(ax1, C, Nx, Ny, dx, dy);
for k = 1:numel(plic_a)
    plot(ax1, [plic_a(k).p1(1), plic_a(k).p2(1)], ...
              [plic_a(k).p1(2), plic_a(k).p2(2)], ...
              'r-');
end
exportgraphics(fig1, fullfile(folder, 'fig_a.png'), 'Resolution', 300);


% Grafico b)
[fig2, ax2] = crear_figura([150 150 580 500]);

xc = ((1:Nx) - 0.5) * dx;
yc = ((1:Ny) - 0.5) * dy;
[Xc, Yc] = meshgrid(xc, yc);

contourf(ax2, Xc, Yc, P_celdas(2:Nx+1, 2:Ny+1)', 15, 'LineColor', 'none');
colormap(ax2, copper);
cb = colorbar(ax2);
cb.Label.String = 'Presión P';
dibujar_solo_malla(ax2, Nx, Ny, dx, dy);

xu = (0:Nx) * dx;
yv = (0:Ny) * dy;
yu = ((1:Ny) - 0.5) * dy;
xv = ((1:Nx) - 0.5) * dx;
[Xu, Yu] = meshgrid(xu, yu);
[Xv, Yv] = meshgrid(xv, yv);
u_real = u_new(1:Nx+1, 2:Ny+1)';
v_real = v_new(2:Nx+1, 1:Ny+1)';

v_max = max(abs([u_real(:); v_real(:)]));
escala = 0.7 * min(dx, dy) / v_max;
quiver(ax2, Xu, Yu, escala * u_real, zeros(size(u_real)), 0, 'b', 'LineWidth', 1.5);
quiver(ax2, Xv, Yv, zeros(size(v_real)), escala * v_real, 0, 'r', 'LineWidth', 1.5);
xlim(ax2, [0 Lx]); ylim(ax2, [0 Ly]);
exportgraphics(fig2, fullfile(folder, 'fig_b.png'), 'Resolution', 300);


% Grafico c)
[fig3, ax3] = crear_figura([200 200 550 500]);
dibujar_malla(ax3, C_new, Nx, Ny, dx, dy);
for k = 1:numel(plic_a)
    plot(ax3, [plic_a(k).p1(1), plic_a(k).p2(1)], ...
              [plic_a(k).p1(2), plic_a(k).p2(2)], ...
              'r-');
end
for k = 1:numel(plic_c)
    plot(ax3, [plic_c(k).p1(1), plic_c(k).p2(1)], ...
              [plic_c(k).p1(2), plic_c(k).p2(2)], ...
              'b--');
end
exportgraphics(fig3, fullfile(folder, 'fig_c.png'), 'Resolution', 300);


% Grafico d)
[fig4, ax4] = crear_figura([250 250 550 500]);
dibujar_malla(ax4, C, Nx, Ny, dx, dy);
plot(ax4, x_curva, y_curva, 'r-');
plot(ax4, xm, ym, 'ko', 'MarkerFaceColor', 'k');
exportgraphics(fig4, fullfile(folder, 'fig_d.png'), 'Resolution', 300);


% Grafico e)
[fig5, ax5] = crear_figura([300 300 550 500]);
dibujar_malla(ax5, C_new, Nx, Ny, dx, dy);
plot(ax5, x_curva, y_curva, 'r-');
plot(ax5, xf, yf, 'ko', 'MarkerFaceColor', 'k');
plot(ax5, xf_adv, yf_adv, 'bo--', 'MarkerFaceColor', 'b');
exportgraphics(fig5, fullfile(folder, 'fig_e.png'), 'Resolution', 300);


% Grafico f)
[fig6, ax6] = crear_figura([350 350 550 500]);
dibujar_malla(ax6, C_new, Nx, Ny, dx, dy);
plot(ax6, xf_adv, yf_adv, 'bo--', 'MarkerFaceColor', 'b');
plot(ax6, xf_bal, yf_bal, 'go-', 'MarkerFaceColor', 'c');
exportgraphics(fig6, fullfile(folder, 'fig_f.png'), 'Resolution', 300);


close all;
fprintf('\nListo.\n');


% FUNCIONES

function [fig, ax] = crear_figura(pos)
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', pos);
    ax = axes('Parent', fig);
    hold(ax, 'on');
    xlabel(ax, 'x');
    ylabel(ax, 'y');
end


function dibujar_malla(ax, C_mat, Nx, Ny, dx, dy)
    for i = 1:Nx
        for j = 1:Ny
            c_val = C_mat(i,j);
            color_celda = [1 - 0.55*c_val, 1 - 0.35*c_val, 1.0];
            rectangle(ax, ...
                'Position', [(i-1)*dx, (j-1)*dy, dx, dy], ...
                'FaceColor', color_celda, ...
                'EdgeColor', [0.6 0.6 0.7]);
            text(ax, (i-0.5)*dx, (j-0.5)*dy, sprintf('%.2f', c_val), ...
                'HorizontalAlignment', 'center', ...
                'FontSize', 8, ...
                'Color', [0.2 0.2 0.2]);
        end
    end
    axis(ax, 'equal');
    xlim(ax, [0 Nx*dx]);
    ylim(ax, [0 Ny*dy]);
end


function dibujar_solo_malla(ax, Nx, Ny, dx, dy)
    for i = 1:Nx
        for j = 1:Ny
            rectangle(ax, ...
                'Position', [(i-1)*dx, (j-1)*dy, dx, dy,], ...
                'FaceColor', 'none', ...
                'EdgeColor', [0.6 0.6 0.7]);
        end
    end
    axis(ax, 'equal');
    xlim(ax, [0 Nx*dx]);
    ylim(ax, [0 Ny*dy]);
end
