"""Formulacion sectorial con simetria en las caras meridionales."""

from __future__ import annotations

from typing import Any

import numpy as np
import ufl
from dolfinx import default_scalar_type, fem
from dolfinx import mesh as dmesh
from mpi4py import MPI
from petsc4py import PETSc

from config import SectorConfig
from fluid import build_fluid_coupling
from mechanics import build_mechanical_forms, build_nonlinear_problem
from simulation import SimulationCase
from utils import (
    AZIM1_TAG,
    AZIM2_TAG,
    OUTER_TAG,
    create_spherical_shell_sector_mesh,
    global_integral,
)


def displacement_transform(phi1: float) -> Any:
    """Devuelve T tal que u_cartesiano = T*w.

    Las componentes de w son:
        w[0] = n(0) . u,
        w[1] = n(phi1) . u,
        w[2] = u_z,
    donde n(phi)=(-sin(phi), cos(phi), 0) es la normal al plano meridional.
    """
    n0 = np.array([0.0, 1.0, 0.0])
    n1 = np.array([-np.sin(phi1), np.cos(phi1), 0.0])
    basis = np.vstack((n0, n1, np.array([0.0, 0.0, 1.0])))

    if abs(np.linalg.det(basis)) < 1.0e-10:
        raise ValueError(
            "Los planos meridionales no definen una transformacion invertible. "
            "Revisa la apertura azimutal del gajo."
        )

    transform_numpy = np.linalg.inv(basis)
    return ufl.as_matrix(transform_numpy.tolist())


def build_symmetry_bcs(
    mesh: dmesh.Mesh,
    facet_tags: dmesh.MeshTags,
    V: fem.FunctionSpace,
    ro: float,
) -> list[fem.DirichletBC]:
    """Impone las dos simetrias meridionales y fija la traslacion axial."""
    tdim = mesh.topology.dim
    fdim = tdim - 1
    mesh.topology.create_connectivity(fdim, tdim)

    zero = default_scalar_type(0.0)
    bcs: list[fem.DirichletBC] = []

    for component, tag in ((0, AZIM1_TAG), (1, AZIM2_TAG)):
        facets = facet_tags.find(tag)
        dofs = fem.locate_dofs_topological(V.sub(component), fdim, facets)
        bcs.append(fem.dirichletbc(zero, dofs, V.sub(component)))

    # El gajo deja libre una traslacion rigida axial. Se fija w[2] en el polo
    # norte para eliminar ese modo sin restringir deformaciones.
    tol = 1.0e-7 * ro

    def at_north_pole(x: np.ndarray) -> np.ndarray:
        return (
            (np.abs(x[0]) < tol)
            & (np.abs(x[1]) < tol)
            & (np.abs(x[2] - ro) < tol)
        )

    V_z, _ = V.sub(2).collapse()
    gauge_dofs = fem.locate_dofs_geometrical((V.sub(2), V_z), at_north_pole)
    if isinstance(gauge_dofs, (tuple, list)):
        dofs_uz_pin = gauge_dofs[0]
    else:
        dofs_uz_pin = gauge_dofs[:, 0]

    # La comprobacion debe ser global: el dof del polo puede estar presente
    # solamente en el rango MPI propietario.
    n_gauge_dofs_global = mesh.comm.allreduce(len(dofs_uz_pin), op=MPI.SUM)
    if n_gauge_dofs_global == 0:
        raise RuntimeError(
            "No se encontro el dof del polo norte para fijar la traslacion axial."
        )

    bcs.append(fem.dirichletbc(zero, dofs_uz_pin, V.sub(2)))
    return bcs


def build_sector_problem(
    config: SectorConfig,
    *,
    mesh_factory=create_spherical_shell_sector_mesh,
    coupling_factory=build_fluid_coupling,
    residual_scales=(1.0, 1.0),
) -> SimulationCase:
    """Construye el problema variacional para el gajo azimutal."""
    comm = MPI.COMM_WORLD
    delta_phi = 2.0 * np.pi * config.sector_fraction

    mesh, facet_tags = mesh_factory(
        comm, config.ri, config.ro, delta_phi, config.mesh_size
    )

    tdim = mesh.topology.dim
    n_cells = mesh.topology.index_map(tdim).size_global
    n_vertices = mesh.geometry.index_map().size_global
    if comm.rank == 0:
        print(
            f"Malla: fraccion=1/{1 / config.sector_fraction:.0f}, "
            f"{n_cells} tetraedros, {n_vertices} vertices"
        )

    # Taylor-Hood: w es el desplazamiento transformado y p_s el multiplicador.
    V = fem.functionspace(mesh, ("Lagrange", 2, (3,)))
    Q = fem.functionspace(mesh, ("Lagrange", 1))
    bcs = build_symmetry_bcs(mesh, facet_tags, V, config.ro)

    T = displacement_transform(delta_phi)

    W = ufl.MixedFunctionSpace(V, Q)
    w_test, q = ufl.TestFunctions(W)
    dw, dp = ufl.TrialFunctions(W)

    w = fem.Function(V, name="transformed_displacement")
    p_s = fem.Function(Q, name="incompressibility_multiplier")
    w.x.array[:] = 0.0
    p_s.x.array[:] = config.mu + config.p_ext
    w.x.scatter_forward()
    p_s.x.scatter_forward()

    # Desplazamiento y prueba fisicos en coordenadas cartesianas.
    u = ufl.dot(T, w)
    v = ufl.dot(T, w_test)

    mu = fem.Constant(mesh, default_scalar_type(config.mu))
    rho = fem.Constant(mesh, default_scalar_type(config.rho))
    fluid_enabled = config.fluid_fraction > 0.0
    p_inner = fem.Constant(
        mesh,
        default_scalar_type(config.p_ext if not fluid_enabled else 0.0),
    )
    p_inner_for_forms = (
        fem.Constant(mesh, default_scalar_type(0.0)) if fluid_enabled else p_inner
    )
    p_outer = fem.Constant(mesh, default_scalar_type(config.p_ext))

    forms = build_mechanical_forms(
        mesh=mesh,
        u=u,
        v=v,
        q=q,
        p_s=p_s,
        mu=mu,
        rho=rho,
        p_inner=p_inner_for_forms,
        p_outer=p_outer,
        B=config.B,
        facet_tags=facet_tags,
        quadrature_degree=config.quadrature_degree,
    )

    fluid_coupling = None
    if fluid_enabled:
        fluid_coupling = coupling_factory(
            mesh=mesh,
            u=u,
            v=v,
            cofF=forms.cofF,
            X=forms.X,
            N=forms.N,
            ds=forms.ds,
            p_g=p_inner,
            p_inner_initial=config.p_ext,
            fluid_fraction=config.fluid_fraction,
            initial_cavity_volume=(4.0 / 3.0) * np.pi * config.ri**3,
            gamma_fg=config.gamma_fg,
            gamma_fs=config.gamma_fs,
            gamma_sg=config.gamma_sg,
            mesh_size=config.mesh_size,
            volume_scale=1.0 / config.sector_fraction,
        )
        residual_u = forms.R_u + fluid_coupling.residual
    else:
        residual_u = forms.R_u

    residuals = [residual_scales[0]*residual_u, residual_scales[1]*forms.R_p]
    unknowns = [w, p_s]
    trial_functions = [dw, dp]

    problem = build_nonlinear_problem(
        residuals=residuals,
        unknowns=unknowns,
        trial_functions=trial_functions,
        config=config,
        petsc_options_prefix="spherical_shell_gajo_",
        bcs=bcs,
    )

    # Recentrado del campo exportado usando el centroide de la superficie
    # externa deformada. No modifica el estado mecanico ni sus tensiones.
    current_area_density = ufl.sqrt(ufl.dot(forms.cofF * forms.N, forms.cofF * forms.N))
    outer_area_form = current_area_density * forms.ds(OUTER_TAG)
    outer_first_moment_z_form = (
        (forms.X[2] + u[2]) * current_area_density * forms.ds(OUTER_TAG)
    )
    z_recenter = fem.Constant(mesh, default_scalar_type(0.0))
    u_centered = ufl.as_vector((u[0], u[1], u[2] - z_recenter))

    V_out = fem.functionspace(mesh, ("Lagrange", 1, (3,)))
    u_out = fem.Function(V_out, name="displacement")
    u_expression = fem.Expression(u_centered, V_out.element.interpolation_points)

    def sync_solution() -> None:
        w.x.scatter_forward()
        p_s.x.scatter_forward()

    def prepare_output() -> None:
        outer_area = global_integral(mesh, outer_area_form)
        if outer_area <= 0.0:
            raise RuntimeError("El area externa deformada no es positiva.")
        outer_first_moment_z = global_integral(mesh, outer_first_moment_z_form)
        z_recenter.value = PETSc.ScalarType(outer_first_moment_z / outer_area)

    def write_displacement(xdmf: Any, time_stamp: float) -> None:
        u_out.interpolate(u_expression)
        u_out.x.scatter_forward()
        xdmf.write_function(u_out, time_stamp)

    def solve_load(pressure_value: float) -> None:
        if fluid_coupling is not None:
            fluid_coupling.solve_load(problem, pressure_value, sync_solution)

    fluid_pressure = (
        fluid_coupling.get_fluid_pressure if fluid_coupling is not None else None
    )

    return SimulationCase(
        mesh=mesh,
        problem=problem,
        p_inner=p_inner,
        p_s=p_s,
        volume_0_form=forms.volume_0_form,
        mean_J_form=forms.mean_J_form,
        rms_J_form=forms.rms_J_form,
        inner_volume_form=forms.inner_volume_form,
        volume_scale=1.0 / config.sector_fraction,
        xdmf_filename=(
            "solution_gajo_fluido.xdmf" if fluid_enabled else "solution_gajo.xdmf"
        ),
        jacobian_plot_filename=(
            "curva_P_J_gajo_fluido.png" if fluid_enabled else "curva_P_J_gajo.png"
        ),
        pv_plot_filename=(
            "curva_Pg_Vint_gajo_fluido.png"
            if fluid_enabled
            else "curva_P_Vint_gajo.png"
        ),
        sync_solution=sync_solution,
        prepare_output=prepare_output,
        write_displacement=write_displacement,
        solve_load=solve_load if fluid_enabled else None,
        fluid_pressure=fluid_pressure,
        pressure_label="p_g" if fluid_enabled else "p_i",
        fluid_enabled=fluid_enabled,
        fluid_coupling=fluid_coupling,
        export_shift=lambda: float(z_recenter.value),
    )
