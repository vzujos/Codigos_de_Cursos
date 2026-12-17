"""Acoplamiento cuasiestatico de liquido parcial y gas en la cavidad."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

import numpy as np
import ufl
from dolfinx import default_scalar_type, fem
from mpi4py import MPI
from petsc4py import PETSc
from scipy.optimize import brentq

from utils import INNER_TAG, global_integral


@dataclass
class FluidCoupling:
    residual: Any
    p_g: fem.Constant
    p_f: fem.Constant
    solve_load: Callable[[Any, float, Callable[[], None]], None]
    get_fluid_pressure: Callable[[], float]


def build_fluid_coupling(
    mesh: Any,
    u: Any,
    v: Any,
    cofF: Any,
    X: Any,
    N: Any,
    ds: Any,
    p_g: fem.Constant,
    p_inner_initial: float,
    fluid_fraction: float,
    initial_cavity_volume: float,
    gamma_fg: float,
    gamma_fs: float,
    gamma_sg: float,
    mesh_size: float,
    volume_scale: float,
) -> FluidCoupling:
    da_vec_cav = -ufl.dot(cofF, N)
    da = ufl.sqrt(ufl.inner(da_vec_cav, da_vec_cav))
    n_cav = da_vec_cav / da
    x = X + u
    r = ufl.sqrt(ufl.inner(x, x))

    z_m = fem.Constant(mesh, default_scalar_type(0.0))
    p_f = fem.Constant(mesh, default_scalar_type(p_inner_initial))
    eps_band = max(0.5 * mesh_size, 1.0e-12)
    phi = x[2] - z_m
    H_gas = 0.5 * (1.0 + ufl.tanh(phi / eps_band))
    H_liquid = 1.0 - H_gas
    delta_contact = ((1 - ufl.tanh(phi / eps_band)** 2) / (2 * eps_band)* ufl.sqrt(1 - n_cav[2]**2 + 1.0e-12))

    two_H = 2.0 / r
    cos_theta = np.clip((gamma_sg - gamma_fs) / gamma_fg, -1.0, 1.0)
    theta_y = float(np.arccos(cos_theta))
    traction = (
        H_liquid * (p_f - gamma_fs * two_H) * n_cav
        + H_gas * (p_g - gamma_sg * two_H) * n_cav
        - gamma_fg * np.sin(theta_y) * delta_contact * n_cav
    )
    residual = -ufl.inner(traction, v) * da * ds(INNER_TAG)

    volume_under_plane = fem.form((x[2] - z_m) * H_liquid * da_vec_cav[2] * ds(INNER_TAG))
    cavity_volume_form = fem.form((1.0 / 3.0) * ufl.dot(x, da_vec_cav) * ds(INNER_TAG))
    area_form = fem.form(da * ds(INNER_TAG))
    mean_radius_form = fem.form(r * da * ds(INNER_TAG))

    def liquid_volume_at(z_value: float, radius: float) -> float:
        z_m.value = PETSc.ScalarType(z_value)
        planar_volume = global_integral(mesh, volume_under_plane) * volume_scale
        theta_0 = np.arccos(np.clip(-z_value / radius, -1.0, 1.0))
        contact_radius = radius * np.sin(theta_0)
        psi = theta_0 - theta_y
        denominator = max((1.0 + np.cos(psi)) ** 2, 1.0e-12)
        cap_volume = (
            np.pi
            * contact_radius**3
            / 3.0
            * ((2.0 + np.cos(psi)) * np.sin(psi))
            / denominator
        )
        return planar_volume - cap_volume

    def update_fluid_state() -> tuple[float, float, float, float]:
        cavity_volume = global_integral(mesh, cavity_volume_form) * volume_scale
        area = global_integral(mesh, area_form)
        radius = global_integral(mesh, mean_radius_form) / area
        fluid_volume = fluid_fraction * initial_cavity_volume
        z_value = brentq(
            lambda candidate: liquid_volume_at(candidate, radius) - fluid_volume,
            -0.999 * radius,
            0.999 * radius,
            xtol=1.0e-10 * radius,
        )
        z_m.value = PETSc.ScalarType(z_value)
        theta_0 = np.arccos(np.clip(-z_value / radius, -1.0, 1.0))
        contact_radius = radius * np.sin(theta_0)
        psi = theta_0 - theta_y
        pressure_jump = -2.0 * gamma_fg * np.sin(psi) / contact_radius
        p_f_target = float(p_g.value) + pressure_jump
        return cavity_volume, radius, z_value, p_f_target

    def solve_load(
        problem: Any,
        pressure_value: float,
        sync_solution: Callable[[], None],
    ) -> None:
        p_g.value = PETSc.ScalarType(pressure_value)
        previous_volume: float | None = None
        relaxation = 0.6

        for _ in range(40):
            old_pressure = float(p_f.value)
            old_height = float(z_m.value)
            problem.solve()
            sync_solution()
            reason = problem.solver.getConvergedReason()
            if reason <= 0:
                raise RuntimeError(f"El solver mecanico no convergio: reason={reason}.")

            cavity_volume, radius, height_target, pressure_target = update_fluid_state()
            error_pressure = abs(pressure_target - old_pressure) / (
                1.0 + abs(pressure_target)
            )
            error_height = abs(height_target - old_height) / radius
            error_volume = (
                np.inf
                if previous_volume is None
                else abs(cavity_volume - previous_volume) / initial_cavity_volume
            )
            if max(error_pressure, error_height, error_volume) < 5.0e-7:
                p_f.value = PETSc.ScalarType(pressure_target)
                z_m.value = PETSc.ScalarType(height_target)
                return

            p_f.value = PETSc.ScalarType(
                old_pressure + relaxation * (pressure_target - old_pressure)
            )
            z_m.value = PETSc.ScalarType(
                old_height + relaxation * (height_target - old_height)
            )
            previous_volume = cavity_volume

        raise RuntimeError("No convergio el acoplamiento solido-fluido.")

    return FluidCoupling(
        residual=residual,
        p_g=p_g,
        p_f=p_f,
        solve_load=solve_load,
        get_fluid_pressure=lambda: float(p_f.value),
    )