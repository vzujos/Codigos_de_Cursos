"""Ejecucion compartida de continuacion en presion y postproceso."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable

import numpy as np
from dolfinx import io
from mpi4py import MPI
from petsc4py import PETSc

from config import SimulationConfig
from plotting import plot_jacobian, plot_P_V
from utils import global_integral


@dataclass
class SimulationCase:
    """Interfaz minima que una formulacion entrega al ejecutor comun."""

    mesh: Any
    problem: Any
    p_inner: Any
    p_s: Any
    volume_0_form: Any
    mean_J_form: Any
    rms_J_form: Any
    inner_volume_form: Any
    volume_scale: float
    xdmf_filename: str
    jacobian_plot_filename: str
    pv_plot_filename: str
    sync_solution: Callable[[], None]
    prepare_output: Callable[[], None]
    write_displacement: Callable[[Any, float], None]


@dataclass
class SimulationResults:
    pressures: np.ndarray
    mean_J: np.ndarray
    rms_J: np.ndarray
    inner_volumes: np.ndarray
    iterations: np.ndarray


def run_pressure_sweep(case: SimulationCase, config: SimulationConfig) -> SimulationResults:
    """Resuelve los incrementos de presion y guarda resultados y graficos."""
    comm = case.mesh.comm

    if comm.rank == 0:
        config.output_dir.mkdir(parents=True, exist_ok=True)
    comm.barrier()

    xdmf_path = config.output_dir / case.xdmf_filename
    pressures = np.linspace(config.p_ext, config.p_g_max, config.n_load_steps)

    volume_0 = global_integral(case.mesh, case.volume_0_form)
    if volume_0 <= 0.0:
        raise RuntimeError("El volumen de referencia calculado no es positivo.")

    mean_J_values: list[float] = []
    rms_J_values: list[float] = []
    inner_volumes: list[float] = []
    iterations: list[int] = []

    with io.XDMFFile(comm, str(xdmf_path), "w") as xdmf:
        xdmf.write_mesh(case.mesh)

        for k, pressure_value in enumerate(pressures, start=1):
            case.p_inner.value = PETSc.ScalarType(pressure_value)
            # Continuacion: la solucion anterior es la inicial del siguiente paso.
            case.problem.solve()

            reason = case.problem.solver.getConvergedReason()
            if reason <= 0:
                raise RuntimeError(
                    f"SNES no convergio en el incremento {k}; converged reason={reason}."
                )

            case.sync_solution()

            mean_J = global_integral(case.mesh, case.mean_J_form) / volume_0
            rms_J = np.sqrt(global_integral(case.mesh, case.rms_J_form) / volume_0)
            inner_volume = global_integral(case.mesh, case.inner_volume_form) * case.volume_scale
            n_iter = int(case.problem.solver.getIterationNumber())

            mean_J_values.append(mean_J)
            rms_J_values.append(rms_J)
            inner_volumes.append(inner_volume)
            iterations.append(n_iter)

            # Algunas formulaciones aplican un recentrado solo al campo de salida.
            case.prepare_output()
            time_stamp = float(pressure_value)
            case.write_displacement(xdmf, time_stamp)
            xdmf.write_function(case.p_s, time_stamp)

            if comm.rank == 0:
                print(
                    f"Paso {k:02d}/{len(pressures)} | "
                    f"p_i={pressure_value / 98.066:10.3f} cmH2O | "
                    f"V_int={inner_volume * 1e9:.3e} muL | "
                    f"media(J)={mean_J:.10f} | "
                    f"RMS(J-1)={rms_J:.3e} | Newton={n_iter}"
                )

    mean_J_array = np.asarray(mean_J_values, dtype=float)
    rms_J_array = np.asarray(rms_J_values, dtype=float)
    inner_volumes_array = np.asarray(inner_volumes, dtype=float)
    iterations_array = np.asarray(iterations, dtype=int)

    if comm.rank == 0:
        plot_jacobian(
            pressures,
            config.mu,
            mean_J_array,
            rms_J_array,
            config.output_dir,
            case.jacobian_plot_filename,
        )
        plot_P_V(
            pressures,
            inner_volumes_array,
            config.mu,
            config.ri,
            config.ro,
            config.p_ext,
            config.output_dir,
            case.pv_plot_filename,
        )

    return SimulationResults(
        pressures=np.asarray(pressures, dtype=float),
        mean_J=mean_J_array,
        rms_J=rms_J_array,
        inner_volumes=inner_volumes_array,
        iterations=iterations_array,
    )
