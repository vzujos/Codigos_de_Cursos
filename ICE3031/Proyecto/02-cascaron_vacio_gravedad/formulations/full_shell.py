"""Formulacion del cascaron completo con restricciones integrales rigidas."""

from __future__ import annotations

from typing import Any

import basix.ufl
import ufl
from dolfinx import default_real_type, default_scalar_type, fem
from mpi4py import MPI

from config import SimulationConfig
from mechanics import build_mechanical_forms, build_nonlinear_problem
from simulation import SimulationCase
from utils import create_spherical_shell_mesh


def build_full_shell_problem(config: SimulationConfig) -> SimulationCase:
    """Construye el problema variacional del cascaron esferico completo."""
    comm = MPI.COMM_WORLD
    mesh, facet_tags = create_spherical_shell_mesh(
        comm, config.ri, config.ro, config.mesh_size
    )

    tdim = mesh.topology.dim
    n_cells = mesh.topology.index_map(tdim).size_global
    n_vertices = mesh.geometry.index_map().size_global
    if comm.rank == 0:
        print(f"Malla: {n_cells} tetraedros, {n_vertices} vertices")

    # Taylor-Hood: desplazamiento vectorial P2 y multiplicador P1.
    V = fem.functionspace(mesh, ("Lagrange", 2, (3,)))
    Q = fem.functionspace(mesh, ("Lagrange", 1))

    # Dos espacios globales R^3 para eliminar traslaciones y rotaciones rigidas.
    real_element = basix.ufl.real_element(
        mesh.basix_cell(), value_shape=(3,), dtype=default_real_type
    )
    R = fem.functionspace(mesh, real_element)

    W = ufl.MixedFunctionSpace(V, Q, R, R)
    v, q, eta_t, eta_r = ufl.TestFunctions(W)
    du, dp, dlam_t, dlam_r = ufl.TrialFunctions(W)

    u = fem.Function(V, name="displacement")
    p_s = fem.Function(Q, name="incompressibility_multiplier")
    lam_t = fem.Function(R, name="translation_multiplier")
    lam_r = fem.Function(R, name="rotation_multiplier")

    u.x.array[:] = 0.0
    p_s.x.array[:] = config.mu + config.p_ext
    lam_t.x.array[:] = 0.0
    lam_r.x.array[:] = 0.0
    for function in (u, p_s, lam_t, lam_r):
        function.x.scatter_forward()

    mu = fem.Constant(mesh, default_scalar_type(config.mu))
    rho = fem.Constant(mesh, default_scalar_type(config.rho))
    p_inner = fem.Constant(mesh, default_scalar_type(config.p_ext))
    p_outer = fem.Constant(mesh, default_scalar_type(config.p_ext))

    forms = build_mechanical_forms(
        mesh=mesh,
        u=u,
        v=v,
        q=q,
        p_s=p_s,
        mu=mu,
        rho=rho,
        p_inner=p_inner,
        p_outer=p_outer,
        B=config.B,
        facet_tags=facet_tags,
        quadrature_degree=config.quadrature_degree,
    )

    # Restricciones integrales: integral(u)=0 e integral(X x u)=0.
    R_u = (
        forms.R_u
        + ufl.dot(lam_t, v) * forms.dx
        + ufl.dot(lam_r, ufl.cross(forms.X, v)) * forms.dx
    )
    R_t = ufl.dot(eta_t, u) * forms.dx
    R_r = ufl.dot(eta_r, ufl.cross(forms.X, u)) * forms.dx

    residuals = [R_u, forms.R_p, R_t, R_r]
    unknowns = [u, p_s, lam_t, lam_r]
    trial_functions = [du, dp, dlam_t, dlam_r]

    problem = build_nonlinear_problem(
        residuals=residuals,
        unknowns=unknowns,
        trial_functions=trial_functions,
        config=config,
        petsc_options_prefix="spherical_shell_",
    )

    V_out = fem.functionspace(mesh, ("Lagrange", 1, (3,)))
    u_out = fem.Function(V_out, name="displacement")

    def sync_solution() -> None:
        for function in (u, p_s, lam_t, lam_r):
            function.x.scatter_forward()

    def prepare_output() -> None:
        # El cascaron completo ya esta expresado respecto de su centro fijado.
        return None

    def write_displacement(xdmf: Any, time_stamp: float) -> None:
        u_out.interpolate(u)
        u_out.x.scatter_forward()
        xdmf.write_function(u_out, time_stamp)

    return SimulationCase(
        mesh=mesh,
        problem=problem,
        p_inner=p_inner,
        p_s=p_s,
        volume_0_form=forms.volume_0_form,
        mean_J_form=forms.mean_J_form,
        rms_J_form=forms.rms_J_form,
        inner_volume_form=forms.inner_volume_form,
        volume_scale=1.0,
        xdmf_filename="solution.xdmf",
        jacobian_plot_filename="curva_P_J.png",
        pv_plot_filename="curva_P_Vint.png",
        sync_solution=sync_solution,
        prepare_output=prepare_output,
        write_displacement=write_displacement,
    )
