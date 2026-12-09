import gmsh
import matplotlib.pyplot as plt
import numpy as np
from dolfinx import fem
from dolfinx.io import gmsh as gmshio
from mpi4py import MPI

# Etiquetas fisicas Gmsh
VOLUME_TAG = 1
INNER_TAG = 11
OUTER_TAG = 12


def create_spherical_shell_mesh(comm: MPI.Comm, ri: float, ro: float, h: float):
    """Genera Omega_0 = {X: ri < |X| < ro} y etiqueta ambas superficies."""
    if not (0.0 < ri < ro):
        raise ValueError("Se requiere 0 < RI < RO.")

    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)

        if comm.rank == 0:
            gmsh.model.add("spherical_shell")

            outer_sphere = gmsh.model.occ.addSphere(0.0, 0.0, 0.0, ro)
            inner_sphere = gmsh.model.occ.addSphere(0.0, 0.0, 0.0, ri)
            cut_result, _ = gmsh.model.occ.cut([(3, outer_sphere)], [(3, inner_sphere)])
            gmsh.model.occ.synchronize()

            volumes = [tag for dim, tag in cut_result if dim == 3]
            volume = volumes[0]
            gmsh.model.addPhysicalGroup(3, [volume], VOLUME_TAG)
            gmsh.model.setPhysicalName(3, VOLUME_TAG, "solid_shell")

            inner_surfaces: list[int] = []
            outer_surfaces: list[int] = []
            boundary = gmsh.model.getBoundary([(3, volume)], oriented=False, recursive=False)
            
            for dim, surface in boundary:
                if dim != 2:
                    continue

                area = gmsh.model.occ.getMass(2, surface)
                if abs(area - 4 * np.pi * ri**2) < abs(area - 4 * np.pi * ro**2):
                    inner_surfaces.append(surface)
                else:
                    outer_surfaces.append(surface)

            if not inner_surfaces or not outer_surfaces:
                raise RuntimeError(
                    "No fue posible identificar las superficies interna y externa."
                )

            gmsh.model.addPhysicalGroup(2, inner_surfaces, INNER_TAG)
            gmsh.model.setPhysicalName(2, INNER_TAG, "inner_surface")
            gmsh.model.addPhysicalGroup(2, outer_surfaces, OUTER_TAG)
            gmsh.model.setPhysicalName(2, OUTER_TAG, "outer_surface")

            gmsh.option.setNumber("Mesh.MeshSizeMin", h)
            gmsh.option.setNumber("Mesh.MeshSizeMax", h)
            gmsh.option.setNumber("Mesh.Algorithm3D", 1)
            gmsh.model.mesh.generate(3)

        # model_to_mesh distribuye la malla creada en el rank 0.
        mesh_data = gmshio.model_to_mesh(gmsh.model, comm, rank=0, gdim=3)
    finally:
        gmsh.finalize()

    if mesh_data.facet_tags is None:
        raise RuntimeError("Gmsh no entrego facet_tags. Verifica los grupos fisicos 2D.")

    return mesh_data.mesh, mesh_data.facet_tags


def global_integral(mesh, expression) -> float:
    """Integra expression sobre el dominio, sumando todos los procesos MPI."""
    local_value = fem.assemble_scalar(fem.form(expression))
    return float(mesh.comm.allreduce(local_value, op=MPI.SUM))


def plot_jacobian(pressures, MU, mean_J_values, rms_J_values, OUTPUT_DIR):
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7.2, 6.5), sharex=True, constrained_layout=True)
    pressure_ratio = pressures / MU

    ax1.plot(pressure_ratio, np.array(mean_J_values)-1, "o-", label=r"$\overline{J}-1$")
    ax1.axhline(0.0, color="black", linestyle="--", linewidth=1.0, label=r"$J-1=0$")
    ax1.set_ylabel(r"Promedio volumetrico $\overline{J}-1$")
    ax1.grid(True, alpha=0.3)
    ax1.legend()

    ax2.plot(pressure_ratio, rms_J_values, "s-", label=r"Error RMS((J-1))")
    ax2.set_xlabel(r"Presion interna impuesta $p_i/\mu$ [-]")
    ax2.set_ylabel(r"Error RMS de J-1")
    ax2.grid(True, which="both", alpha=0.3)
    ax2.legend()

    fig.suptitle("Incompresibilidad del cascaron")
    fig.savefig(OUTPUT_DIR / "jacobiano_vs_presion.png", dpi=220)
    plt.close(fig)

    print("\nResultados escritos en:", OUTPUT_DIR.resolve())
    print("  - jacobiano_vs_presion.png")


def plot_P_V(pressures, inner_volumes, mu_val, ri, ro, p_ext, output_dir):
    """Grafica la presion interna frente al volumen interior del cascaron."""
    fig, ax = plt.subplots(figsize=(7.2, 5.2), constrained_layout=True)
    PaCMH2O = 98.066  # Pa por cmH2O

    # Curva analitica exacta en la rama estable (hasta el punto limite o P_INT_MAX)
    lam_grid = np.linspace(1.0, 2.5, 4000)
    lam_o_grid = (1.0 + (ri / ro) ** 3 * (lam_grid**3 - 1.0)) ** (1.0 / 3.0)
    p_ana_full = p_ext + mu_val * (2.0 / lam_o_grid + 0.5 / lam_o_grid**4 - 2.0 / lam_grid - 0.5 / lam_grid**4)
    idx_peak = int(np.argmax(p_ana_full))
    p_branch = p_ana_full[: idx_peak + 1]
    lam_branch = lam_grid[: idx_peak + 1]

    p_max = float(np.max(pressures))
    if p_max <= p_branch[-1]:
        lam_max = float(np.interp(p_max, p_branch, lam_branch))
        lam_plot = np.linspace(1.0, lam_max, 300)
    else:
        lam_plot = lam_branch

    lam_o_plot = (1.0 + (ri / ro) ** 3 * (lam_plot**3 - 1.0)) ** (1.0 / 3.0)
    p_ana_plot = p_ext + mu_val * (2.0 / lam_o_plot + 0.5 / lam_o_plot**4 - 2.0 / lam_plot - 0.5 / lam_plot**4)

    numerical_c = np.cbrt(inner_volumes / ((4/3) * np.pi * ri**3))
    ax.plot(lam_plot, (p_ana_plot - p_ext) / PaCMH2O, "--", color="black", linewidth=1.4, label="Solucion analitica")
    ax.plot(numerical_c, (pressures - p_ext) / PaCMH2O, "o-", linewidth=1.8, markersize=5.5, label="FEM")

    ax_top = ax.secondary_xaxis("top", (
        lambda C: 4/3 * np.pi * (C * ri) ** 3 * 1e9,
        lambda V: np.cbrt(V * 1e-9 / (4/3 * np.pi)) / ri,
    ))
    
    ax_right = ax.secondary_yaxis("right", (
        lambda p: p * PaCMH2O / mu_val, 
        lambda pmu: pmu * mu_val / PaCMH2O
    ))

    ax.set_xlabel(r"Estiramiento interno $C = r_i/R_i$ [-]")
    ax.set_ylabel(r"Presion interna $p_i-p_{ext}$ [cmH$_2$O]")
    ax_top.set_xlabel(r"Volumen interior $V_{int}$ [$\mu$L]")
    ax_right.set_ylabel(r"Presión interna $\Delta p /\mu$ [-]")

    ax.grid(True, alpha=0.3)
    ax.legend()

    fig.savefig(output_dir / "presion_vs_volumen_interior.png", dpi=220)
    plt.close(fig)

    print("  - presion_vs_volumen_interior.png")
