"""Acoplamiento cuasiestatico de liquido parcial y gas en la cavidad."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

import numpy as np
import ufl
from dolfinx import default_scalar_type, fem
from petsc4py import PETSc
from scipy.optimize import brentq
from curvatura_analitica_radial import (
    #phi_actual_con_liquido_conservado,
    resolver_sistema,
)
from utils import INNER_TAG, global_integral


@dataclass
class FluidCoupling:
    residual: Any
    p_g: fem.Constant
    p_f: fem.Constant
    solve_load: Callable[[Any, float, Callable[[], None]], None]
    get_fluid_pressure: Callable[[], float]
    set_fluid_state: Callable[[float, float], None]
    probe: Callable[[float], tuple[float, float, float, float]]
    get_height: Callable[[], float]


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
    *,
    startup: str = 'ramp',
    contact_width: float | None = None,
) -> FluidCoupling:
    da_vec_cav = -ufl.dot(cofF, N)
    da = ufl.sqrt(ufl.inner(da_vec_cav, da_vec_cav))
    n_cav = da_vec_cav / da
    x = X + u
    r = ufl.sqrt(ufl.inner(x, x))

    z_m = fem.Constant(mesh, default_scalar_type(0.0))
    p_f = fem.Constant(mesh, default_scalar_type(p_inner_initial))
    initial_fill = min(0.25, fluid_fraction) if startup == 'fraction' else fluid_fraction
    active_fill = fem.Constant(mesh,default_scalar_type(initial_fill))
    requested_width = contact_width if contact_width is not None else max(0.5*mesh_size,1e-12)
    eps_band = fem.Constant(mesh, default_scalar_type(requested_width))
    phi = x[2] - z_m
    H_gas = (1 + ufl.tanh(phi / eps_band)) / 2
    H_liquid = 1 - H_gas
    delta_contact = ((1 - ufl.tanh(phi / eps_band)** 2) / (2 * eps_band)* ufl.sqrt(1 - n_cav[2]**2 + 1.0e-12))

    two_H = 2 / r
    cos_theta = np.clip((gamma_sg - gamma_fs) / gamma_fg, -1.0, 1.0)
    theta_y = float(np.arccos(cos_theta))

    reference_radius = (3 * initial_cavity_volume / (4 * np.pi)) ** (1/3)

    def radial_startup_state(radius: float, reference_fill: float) -> tuple[float, float]:
        deformation = radius / reference_radius
        phi = reference_fill / deformation**3 
        if not 0.0 < phi < 1.0:
            raise ValueError(f"La fraccion radial inicial debe estar en (0, 1); se obtuvo {phi:.8g}.")
        _, meniscus_radius, alpha, _ = resolver_sistema(radius, phi, theta_y)
        curvature = 0.0 if np.isinf(meniscus_radius) else 1.0 / meniscus_radius
        height = radius * np.cos(alpha)
        pressure = float(p_g.value) - 2.0 * gamma_fg * curvature
        return height, pressure

    traction = (
        H_liquid * (p_f - gamma_fs * two_H) * n_cav
        + H_gas * (p_g - gamma_sg * two_H) * n_cav
        - gamma_fg * np.sin(theta_y) * delta_contact * n_cav
    )
    traction_scale = fem.Constant(mesh, default_scalar_type(1.0))
    residual = -traction_scale * ufl.inner(traction, v) * da * ds(INNER_TAG)

    volume_under_plane = fem.form((x[2] - z_m) * H_liquid * da_vec_cav[2] * ds(INNER_TAG))
    cavity_volume_form = fem.form((1 / 3) * ufl.dot(x, da_vec_cav) * ds(INNER_TAG))
    area_form = fem.form(da * ds(INNER_TAG))
    mean_radius_form = fem.form(r * da * ds(INNER_TAG))

    def liquid_volume_at(z_value: float, radius: float) -> float:
        z_m.value = PETSc.ScalarType(z_value)
        planar_volume = global_integral(mesh, volume_under_plane) * volume_scale
        theta_0 = np.arccos(np.clip(-z_value / radius, -1.0, 1.0))
        contact_radius = radius * np.sin(theta_0)
        psi = theta_0 - theta_y
        denominator = max((1.0 + np.cos(psi)) ** 2, 1.0e-12)
        cap_volume = (np.pi * contact_radius**3 / 3 * ((2 + np.cos(psi)) * np.sin(psi))/ denominator)
        return planar_volume - cap_volume

    def cavity_geometry() -> tuple[float, float]:
        cavity_volume = global_integral(mesh, cavity_volume_form) * volume_scale
        area = global_integral(mesh, area_form)
        radius = global_integral(mesh, mean_radius_form) / area
        return cavity_volume, radius

    def pressure_for_height(z_value: float, radius: float) -> float:
        theta_0 = np.arccos(np.clip(-z_value / radius, -1.0, 1.0))
        contact_radius = radius * np.sin(theta_0)
        psi = theta_0 - theta_y
        pressure_jump = -2 * gamma_fg * np.sin(psi) / contact_radius
        p_f_target = float(p_g.value) + pressure_jump
        return p_f_target

    def probe(z_value: float):
        cavity_volume, radius = cavity_geometry()
        if abs(z_value) >= 0.999*radius:
            raise ValueError("Meniscus height outside the original ±0.999 r_eff interval")
        return cavity_volume, radius, liquid_volume_at(z_value,radius), pressure_for_height(z_value,radius)

    def set_fluid_state(pressure_value, height_value):
        p_f.value = PETSc.ScalarType(pressure_value)
        z_m.value = PETSc.ScalarType(height_value)

    def update_fluid_state() -> tuple[float, float, float, float]:
        cavity_volume, radius = cavity_geometry()
        fluid_volume = float(active_fill.value) * initial_cavity_volume
        def residual(candidate):
            return liquid_volume_at(candidate,radius) - fluid_volume

        lo, hi = -0.999 * radius, 0.999 * radius
        try:
            z_value = brentq(residual, lo, hi, xtol=1.0e-10 * radius)
        except ValueError as exc:
            print(f"liquid bracket p_g={float(p_g.value):.6g} scale={float(traction_scale.value):.4f} "
                  f"V_cav/V_f={cavity_volume/fluid_volume:.7f} "
                  f"errors/V_f=[{residual(lo)/fluid_volume:+.7e}, {residual(hi)/fluid_volume:+.7e}]",
                  flush=True)
            raise
        z_m.value = PETSc.ScalarType(z_value)
        return cavity_volume, radius, z_value, pressure_for_height(z_value,radius)

    started = False

    def advance(problem, sync_solution, control, target, initial_step, minimum_step, label):
        step = initial_step
        while abs(float(control.value) - target) > 1e-12 * max(1.0, abs(target)):
            old = float(control.value)
            fields = problem.u
            snapshots = [field.x.array.copy() for field in fields]
            saved_pressure, saved_z = float(p_f.value), float(z_m.value)
            value = old + np.sign(target-old)*min(step,abs(target-old))
            control.value = PETSc.ScalarType(value)
            try:
                converge_coupling(problem,sync_solution)
            except (PETSc.Error, RuntimeError, ValueError) as error:
                for field, snapshot in zip(fields,snapshots):
                    field.x.array[:] = snapshot
                sync_solution()
                p_f.value, z_m.value = saved_pressure, saved_z
                control.value = PETSc.ScalarType(old)
                step *= 0.5
                print(f"{label} retry from {old:.8g}; trial {value:.8g}; step {step:.8g}; {error}",flush=True)
                if step < minimum_step:
                    raise RuntimeError(f"{label} stalled at {old:.8g} moving toward {target:.8g}") from error
            else:
                print(f"{label} accepted {value:.8g}",flush=True)
                step = min(initial_step,1.4*step)

    def solve_with_fill_continuation(problem, pressure_value, sync_solution):
        nonlocal started
        if not started:
            p_g.value = PETSc.ScalarType(pressure_value)
            eps_band.value = PETSc.ScalarType(requested_width)
            traction_scale.value = PETSc.ScalarType(0.0)
            _, radius = cavity_geometry()
            height, pressure = radial_startup_state(radius, float(active_fill.value))
            z_m.value = height
            p_f.value = pressure
            converge_coupling(problem,sync_solution)
            z_m.value = height
            p_f.value = pressure
            advance(problem,sync_solution,traction_scale,1.0,0.06,0.0008,"traction scale")
            advance(problem,sync_solution,active_fill,fluid_fraction,0.02,0.00015,"liquid fill")
            started = True
        else:
            advance(problem,sync_solution,p_g,pressure_value,125.0,0.5,"gas pressure (Pa)")

    def solve_with_traction_ramp(
        problem: Any,
        pressure_value: float,
        sync_solution: Callable[[], None],
    ) -> None:
        p_g.value = PETSc.ScalarType(pressure_value)
        nonlocal started
        if not started:
            _, radius = cavity_geometry()
            height, pressure = radial_startup_state(radius, float(active_fill.value))
            z_m.value = height
            p_f.value = pressure
            for index, weight in enumerate(np.linspace(0.0, 1.0, 21)):
                print(f'Initial traction scale {weight:.2f}', flush=True)
                traction_scale.value = weight
                converge_coupling(problem, sync_solution)
                if index == 0:
                    z_m.value = height
                    p_f.value = pressure
            started = True
            return
        converge_coupling(problem, sync_solution)

    def converge_coupling(problem, sync_solution):
        previous_volume: float | None = None
        relaxation = 0.5

        for _ in range(100):
            old_pressure = float(p_f.value)
            old_height = float(z_m.value)
            problem.solve()
            sync_solution()
            reason = problem.solver.getConvergedReason()
            if reason <= 0:
                raise RuntimeError(f"El solver mecanico no convergio: reason={reason}.")

            cavity_volume, radius, height_target, pressure_target = update_fluid_state()
            error_pressure = abs(pressure_target - old_pressure) / (1 + abs(pressure_target))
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

            p_f.value = PETSc.ScalarType(old_pressure + relaxation * (pressure_target - old_pressure))
            z_m.value = PETSc.ScalarType(old_height + relaxation * (height_target - old_height))
            previous_volume = cavity_volume

        raise RuntimeError("No convergio el acoplamiento solido-fluido.")

    return FluidCoupling(
        residual=residual,
        p_g=p_g,
        p_f=p_f,
        solve_load=solve_with_fill_continuation if startup == 'fraction' else solve_with_traction_ramp,
        get_fluid_pressure=lambda: float(p_f.value),
        set_fluid_state=set_fluid_state,
        probe=probe,
        get_height=lambda: float(z_m.value),
    )