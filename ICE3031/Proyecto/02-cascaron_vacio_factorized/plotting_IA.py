"""Graficos basicos de los resultados de las simulaciones."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


CMH2O_TO_PA = 98.066


def _save_figure(fig: plt.Figure, output_dir: Path, filename: str) -> None:
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(output_dir / filename, dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_jacobian(
    pressures: np.ndarray,
    mu: float,
    mean_J: np.ndarray,
    rms_J: np.ndarray,
    output_dir: Path,
    filename: str,
) -> None:
    """Grafica la media de J y el RMS de J-1 en funcion de la presion."""
    pressure_cm_h2o = np.asarray(pressures, dtype=float) / CMH2O_TO_PA
    mean_J = np.asarray(mean_J, dtype=float)
    rms_J = np.asarray(rms_J, dtype=float)

    fig, ax_mean = plt.subplots(figsize=(7.0, 4.5))
    ax_mean.plot(pressure_cm_h2o, mean_J, "o-", label="Media de J")
    ax_mean.axhline(1.0, color="black", linewidth=1.0, linestyle="--", label="J = 1")
    ax_mean.set_xlabel("Presion interna [cmH2O]")
    ax_mean.set_ylabel("Media de J [-]")
    ax_mean.grid(True, alpha=0.3)

    ax_rms = ax_mean.twinx()
    ax_rms.plot(
        pressure_cm_h2o,
        rms_J,
        "s-",
        color="tab:red",
        label="RMS(J-1)",
    )
    ax_rms.set_ylabel("RMS(J-1) [-]")

    lines_1, labels_1 = ax_mean.get_legend_handles_labels()
    lines_2, labels_2 = ax_rms.get_legend_handles_labels()
    ax_mean.legend(lines_1 + lines_2, labels_1 + labels_2, loc="best")
    ax_mean.set_title(f"Incompresibilidad (mu = {mu:.4g} Pa)")
    _save_figure(fig, Path(output_dir), filename)


def plot_P_V(
    pressures: np.ndarray,
    volumes: np.ndarray,
    mu: float,
    ri: float,
    ro: float,
    p_ext: float,
    output_dir: Path,
    filename: str,
) -> None:
    """Grafica diferencia de presion versus volumen interno de la cavidad."""
    delta_pressure_cm_h2o = (
        np.asarray(pressures, dtype=float) - float(p_ext)
    ) / CMH2O_TO_PA
    volume_ul = np.asarray(volumes, dtype=float) * 1.0e9
    initial_cavity_volume_ul = (4.0 / 3.0) * np.pi * float(ri) ** 3 * 1.0e9
    shell_volume_ul = (4.0 / 3.0) * np.pi * (float(ro) ** 3 - float(ri) ** 3) * 1.0e9

    fig, ax = plt.subplots(figsize=(7.0, 4.5))
    ax.plot(volume_ul, delta_pressure_cm_h2o, "o-", label="Simulacion")
    ax.axvline(
        initial_cavity_volume_ul,
        color="black",
        linewidth=1.0,
        linestyle="--",
        label="Volumen inicial de cavidad",
    )
    ax.set_xlabel("Volumen interno [µL]")
    ax.set_ylabel("Diferencia de presion $p_i-p_e$ [cmH2O]")
    ax.set_title(
        f"Curva presion-volumen (mu = {mu:.4g} Pa; volumen solido inicial = {shell_volume_ul:.4g} µL)"
    )
    ax.grid(True, alpha=0.3)
    ax.legend(loc="best")
    _save_figure(fig, Path(output_dir), filename)
