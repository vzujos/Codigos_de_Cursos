import matplotlib.pyplot as plt
import numpy as np


def plot_jacobian(pressures, MU, mean_J_values, rms_J_values, OUTPUT_DIR, name):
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
    fig.savefig(OUTPUT_DIR / name, dpi=220)
    plt.close(fig)



def plot_P_V(pressures, volumes, mu_val, ri, ro, p_ext, output_dir, name):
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

    volume_ratio_ana = lam_plot**3
    volume_ratio_numerical = np.asarray(volumes) / ((4/3) * np.pi * ri**3)
    ax.plot(volume_ratio_ana, (p_ana_plot - p_ext) / PaCMH2O, "--", color="black", linewidth=1.4, label="Solucion analitica")
    ax.plot(volume_ratio_numerical, (pressures - p_ext) / PaCMH2O, "o-", linewidth=1.8, markersize=5.5, label="FEM")

    reference_volume = (4/3) * np.pi * ri**3
    ax_top = ax.secondary_xaxis("top", (
        lambda volume_ratio: reference_volume * volume_ratio * 1e9,
        lambda volume_uL: volume_uL * 1e-9 / reference_volume,
    ))
    
    ax_right = ax.secondary_yaxis("right", (
        lambda p: p * PaCMH2O / mu_val, 
        lambda pmu: pmu * mu_val / PaCMH2O
    ))

    ax.set_xlabel(r"Volumen interno relativo $V/V_0=C^3$ [-]")
    ax.set_ylabel(r"Presion interna $p_i-p_{ext}$ [cmH$_2$O]")
    ax_top.set_xlabel(r"Volumen interior $V_{int}$ [$\mu$L]")
    ax_right.set_ylabel(r"Presión interna $\Delta p /\mu$ [-]")

    ax.grid(True, alpha=0.3)
    ax.legend()

    fig.savefig(output_dir / name, dpi=220)
    plt.close(fig)


def plot_gas_pressure_volume(pressures, volumes, ri, p_ext, output_dir, name):
    """Grafica la presion impuesta del gas frente al volumen de cavidad."""
    fig, ax = plt.subplots(figsize=(7.2, 5.2), constrained_layout=True)
    pressure_cm_h2o = (np.asarray(pressures) - p_ext) / 98.066
    volume_ratio = np.asarray(volumes) / ((4.0 / 3.0) * np.pi * ri**3)

    ax.plot(volume_ratio, pressure_cm_h2o, "o-", linewidth=1.8, markersize=5.5)
    ax.set_xlabel(r"Volumen interno relativo $V/V_0=C^3$ [-]")
    ax.set_ylabel(r"Presion impuesta del gas $p_g-p_{ext}$ [cmH$_2$O]")
    ax.grid(True, alpha=0.3)
    fig.savefig(output_dir / name, dpi=220)
    plt.close(fig)
