"""Formas mecanicas comunes a las dos formulaciones del cascaron."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import dolfinx.fem.petsc
import numpy as np
import ufl
from dolfinx import default_scalar_type, fem

from config import SimulationConfig
from utils import INNER_TAG, OUTER_TAG


@dataclass
class MechanicalForms:
    """Expresiones UFL comunes y formas de postproceso."""
    R_u: Any
    R_p: Any
    F: Any
    J: Any
    cofF: Any
    P: Any
    X: Any
    N: Any
    dx: Any
    ds: Any
    volume_0_form: Any
    mean_J_form: Any
    rms_J_form: Any
    inner_volume_form: Any


def build_mechanical_forms(
    mesh: Any,
    u: Any,
    v: Any,
    q: Any,
    p_s: fem.Function,
    mu: fem.Constant,
    beta: fem.Constant,
    rho: fem.Constant,
    p_inner: fem.Constant,
    p_outer: fem.Constant,
    B: tuple[float, float, float],
    facet_tags: Any,
    quadrature_degree: int = 5,
) -> MechanicalForms:
    """Construye cinemатика, constitutiva y residuos compartidos.

    ``u`` y ``v`` deben ser el desplazamiento cartesiano fisico y su funcion
    de prueba cartesiana. En el gajo pueden ser expresiones UFL obtenidas tras
    transformar los grados de libertad; esta funcion no conoce esa
    transformacion.
    """
    X = ufl.SpatialCoordinate(mesh)
    I = ufl.Identity(3)
    F = I + ufl.grad(u)
    J = ufl.det(F)
    cofF = J * ufl.inv(F).T
    N = ufl.FacetNormal(mesh)

    # Neo-Hooke incomprensible: P = mu*F - p_s*cof(F).
    #P = mu * F - p_s * cofF
    # Exponencial de Ogden: W = mu/(2*beta)*(exp(beta*(I1-3))-1) - p_s*(J-1), P = mu*exp(beta*(I1-3))*F - p_s*cof(F)
    I1 = ufl.inner(F, F)
    P = mu * ufl.exp(beta * (I1 - 3.0)) * F - p_s * cofF

    metadata = {"quadrature_degree": quadrature_degree}
    dx = ufl.Measure("dx", domain=mesh, metadata=metadata)
    ds = ufl.Measure("ds", domain=mesh, subdomain_data=facet_tags, metadata=metadata)

    body_force = fem.Constant(mesh, default_scalar_type(rho) * np.asarray(B, dtype=default_scalar_type))

    # La presion compresiva tiene traccion actual -p*n. Aplicando Nanson,
    # la contribucion nominal se incorpora con signo positivo al residuo.
    R_u = (
        ufl.inner(P, ufl.grad(v)) * dx
        + p_inner * ufl.dot(cofF * N, v) * ds(INNER_TAG)
        + p_outer * ufl.dot(cofF * N, v) * ds(OUTER_TAG)
    )
    R_u -= ufl.dot(body_force, v) * dx

    R_p = -q * (J - 1.0) * dx

    # V_int = -(1/3) int_(superficie interna de referencia)
    #                 (X+u) . (cof(F) N) dA.
    inner_volume_form = -(1/3) * ufl.dot(X + u, cofF * N) * ds(INNER_TAG)

    return MechanicalForms(
        R_u=R_u,
        R_p=R_p,
        F=F,
        J=J,
        cofF=cofF,
        P=P,
        X=X,
        N=N,
        dx=dx,
        ds=ds,
        volume_0_form=1.0 * dx,
        mean_J_form=J * dx,
        rms_J_form=(J - 1.0) ** 2 * dx,
        inner_volume_form=inner_volume_form,
    )


def build_nonlinear_problem(
    residuals: Sequence[Any],
    unknowns: Sequence[fem.Function],
    trial_functions: Sequence[Any],
    config: SimulationConfig,
    petsc_options_prefix: str,
    bcs: Sequence[Any] | None = None,
) -> Any:
    """Construye el jacobiano consistente y el problema no lineal DOLFINx."""
    if not (len(residuals) == len(unknowns) == len(trial_functions)):
        raise ValueError("residuals, unknowns y trial_functions deben tener igual longitud.")

    jacobian = [
        [ufl.derivative(R_i, u_j, d_j) for u_j, d_j in zip(unknowns, trial_functions)]
        for R_i in residuals
    ]

    kwargs: dict[str, Any] = {
        "J": jacobian,
        "kind": "mpi",
        "petsc_options_prefix": petsc_options_prefix,
        "petsc_options": config.petsc_options(),
    }
    if bcs is not None:
        kwargs["bcs"] = list(bcs)

    return dolfinx.fem.petsc.NonlinearProblem(residuals, unknowns, **kwargs)
