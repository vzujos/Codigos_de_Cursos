"""Cascaron esferico hiperelastico e incompresible en un gajo pole-to-pole.

DOLFINx 0.11+; material neo-Hookeano incompresible y formulacion mixta
Taylor-Hood P2/P1 para desplazamiento y multiplicador de incomprensibilidad.

El gajo representa una fraccion azimutal del cascaron completo. Sus dos caras
laterales son planos meridionales que pasan por el eje polar. La simetria se
impone exactamente en la componente normal de cada cara mediante un cambio
lineal de las componentes del desplazamiento.
"""

from __future__ import annotations

from pathlib import Path

import dolfinx.fem.petsc
import numpy as np
import ufl
from dolfinx import default_scalar_type, fem, io
from dolfinx import mesh as dmesh
from mpi4py import MPI
from petsc4py import PETSc

from plotting import plot_jacobian, plot_P_V
from utils import (
    AZIM1_TAG,
    AZIM2_TAG,
    INNER_TAG,
    OUTER_TAG,
    create_spherical_shell_sector_mesh,
    global_integral,
)

# PARAMETROS
RI = 100e-6             # radio interno de referencia [m]
RO = RI + 20e-6         # radio externo de referencia [m]
MU = 10.33e3            # modulo de corte neo-Hookeano [Pa]
P_EXT = 0.0             # presion externa fija [Pa]
P_g_max = 23 * 98.066   # presion interna maxima [Pa]

SECTOR_FRACTION = 1/16
B = [0, 0, -9.81]  # gravedad [m/s^2]
N_LOAD_STEPS = 10


# Tamano de elemento. Hacer estudio de convergencia; usar varios elementos
# a traves del espesor para resultados cuantitativos.
MESH_SIZE = 1.8e-5      # [m]; el espesor actual es 20 um

OUTPUT_DIR = Path("resultados")
OUTPUT_DIR.mkdir(exist_ok=True)
xdmf_path = OUTPUT_DIR / "solution_gajo.xdmf"


def displacement_transform(phi1: float):
    """Devuelve T tal que u_cartesiano = T*w.

    Las componentes de w se definen como
        w[0] = n(0) . u,
        w[1] = n(phi1) . u,
        w[2] = u_z,
    con n(phi)=(-sin(phi), cos(phi), 0), normal al plano meridional.

    Asi las dos condiciones oblicuas de simetria pasan a ser condiciones
    escalares de Dirichlet sobre componentes distintas de w.
    """
    n0 = np.array([0, 1, 0])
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
    """Construye las dos simetrias meridionales y elimina la traslacion en z.

    El espacio V contiene las componentes transformadas w, no las componentes
    cartesianas directas del desplazamiento. Se impone w[0]=0 en phi=phi0 y
    w[1]=0 en phi=phi1, que equivale a u.n=0 en cada plano.

    Las dos caras dejan libre una traslacion rigida a lo largo del eje z. Se
    fija un unico dof u_z en el polo norte (gauge), sin restringir deformaciones
    ni tensiones; solo selecciona el origen de la traslacion rigida.
    """
    tdim = mesh.topology.dim
    fdim = tdim - 1
    mesh.topology.create_connectivity(fdim, tdim)

    zero = default_scalar_type(0.0)
    bcs: list[fem.DirichletBC] = []

    for component, tag in ((0, AZIM1_TAG), (1, AZIM2_TAG)):
        facets = facet_tags.find(tag)
        dofs = fem.locate_dofs_topological(V.sub(component), fdim, facets)
        bcs.append(fem.dirichletbc(zero, dofs, V.sub(component)))

    # El desplazamiento axial es w[2]. Se fija en el polo norte, que es un
    # vertice geometrico comun a las dos caras meridionales.
    tol = 1.0e-7 * ro

    def at_north_pole(x):
        return ((np.abs(x[0]) < tol) & (np.abs(x[1]) < tol) & (np.abs(x[2] - ro) < tol))

    # locate_dofs_geometrical no puede tabular coordenadas directamente sobre
    # un subespacio no colapsado (V.sub(2)). Se localizan los dofs usando el
    # espacio colapsado y se conserva el mapa hacia el espacio padre mediante
    # el par (V.sub(2), V_z). El resultado tiene dos columnas:
    # [dof_en_V_sub, dof_en_V_z].
    V_z, _ = V.sub(2).collapse()
    gauge_dofs = fem.locate_dofs_geometrical((V.sub(2), V_z), at_north_pole)
    dofs_uz_pin = gauge_dofs[0] if isinstance(gauge_dofs, (tuple, list)) else gauge_dofs[:, 0]
    #n_gauge_dofs_global = mesh.comm.allreduce(gauge_dofs.shape[0], op=MPI.SUM)
    #if n_gauge_dofs_global == 0:
    if len(dofs_uz_pin) == 0:
        raise RuntimeError("No se encontro el dof del polo norte para fijar la traslacion rigida.")
    bcs.append(fem.dirichletbc(zero, dofs_uz_pin, V.sub(2)))
    #bcs.append(fem.dirichletbc(zero, gauge_dofs, V.sub(2)))

    return bcs


# -----------------------------------------------------------------------------
# Problema variacional y resolucion
# -----------------------------------------------------------------------------
def main():
    comm = MPI.COMM_WORLD

    delta_phi = 2.0 * np.pi * SECTOR_FRACTION

    mesh, facet_tags = create_spherical_shell_sector_mesh(comm, RI, RO, delta_phi, MESH_SIZE)

    tdim = mesh.topology.dim
    n_cells = mesh.topology.index_map(tdim).size_global
    n_vertices = mesh.geometry.index_map().size_global
    if comm.rank == 0:
        print(f"Malla: fraccion=1/{1/SECTOR_FRACTION:.0f}, {n_cells} tetraedros, {n_vertices} vertices")

    # Taylor-Hood: w vectorial P2 (componentes transformadas) y p_s escalar P1.
    V = fem.functionspace(mesh, ("Lagrange", 2, (3,)))
    Q = fem.functionspace(mesh, ("Lagrange", 1))

    bcs = build_symmetry_bcs(mesh, facet_tags, V, RO)

    # El desconocido w no es el desplazamiento cartesiano. El desplazamiento
    # fisico es u = T*w y se usa asi en F, P, cargas y postproceso.
    T = displacement_transform(delta_phi)

    W = ufl.MixedFunctionSpace(V, Q)
    w_test, q = ufl.TestFunctions(W)
    dw, dp = ufl.TrialFunctions(W)

    w = fem.Function(V, name="transformed_displacement")
    p_s = fem.Function(Q, name="incompressibility_multiplier")

    w.x.array[:] = 0.0
    p_s.x.array[:] = MU + P_EXT
    w.x.scatter_forward()
    p_s.x.scatter_forward()

    u = ufl.dot(T, w)              # desplazamiento cartesiano fisico
    v = ufl.dot(T, w_test)         # desplazamiento virtual cartesiano

    mu = fem.Constant(mesh, default_scalar_type(MU))
    p_inner = fem.Constant(mesh, default_scalar_type(P_EXT))
    p_outer = fem.Constant(mesh, default_scalar_type(P_EXT))

    # Cinematica total-Lagrangiana.
    X = ufl.SpatialCoordinate(mesh)
    I = ufl.Identity(3)
    F = I + ufl.grad(u)
    J = ufl.det(F)
    cofF = J * ufl.inv(F).T
    N = ufl.FacetNormal(mesh)

    # Neo-Hooke incompresible: P = mu*F - p_s*cof(F).
    P = mu * F - p_s * cofF

    dx = ufl.Measure("dx", mesh, metadata={"quadrature_degree": 5})
    ds = ufl.Measure("ds",mesh, subdomain_data=facet_tags, metadata={"quadrature_degree": 5})

    # En las caras meridionales u.n=0 se impone fuertemente. Las tracciones
    # tangenciales quedan naturales (nulas), como corresponde a la simetria.
    # Las presiones interna y externa siguen siendo cargas seguidoras.
    R_u = (
        ufl.inner(P, ufl.grad(v)) * dx
        + p_inner * ufl.dot(cofF * N, v) * ds(INNER_TAG)
        + p_outer * ufl.dot(cofF * N, v) * ds(OUTER_TAG)
    )

    # Restriccion local de incomprensibilidad: J=1 en sentido mixto.
    R_p = -q * (J - 1.0) * dx

    residuals = [R_u, R_p]
    unknowns = [w, p_s]
    trial_functions = [dw, dp]

    jacobian = [
        [ufl.derivative(Ri, uj, d_j) for uj, d_j in zip(unknowns, trial_functions)]
        for Ri in residuals
    ]

    petsc_options = {
        "snes_type": "newtonls",
        "snes_linesearch_type": "bt",
        "snes_rtol": 1.0e-8,
        "snes_atol": 1.0e-10,
        "snes_max_it": 40,
        "snes_error_if_not_converged": True,
        "ksp_type": "preonly",
        "pc_type": "lu",
        "pc_factor_mat_solver_type": "mumps",
        "ksp_error_if_not_converged": True,
    }

    problem = fem.petsc.NonlinearProblem(
        residuals,
        unknowns,
        bcs=bcs,
        J=jacobian,
        kind="mpi",
        petsc_options_prefix="spherical_shell_gajo_",
        petsc_options=petsc_options,
    )

    # Volumen de referencia y expresiones para monitorizar J y V_int.
    volume_0 = global_integral(mesh, 1.0 * dx)
    mean_J_form = J * dx
    rms_J_form = (J - 1.0) ** 2 * dx

    # El flujo en las caras meridionales es nulo porque permanecen en sus
    # planos (X+u). La integral sobre INNER_TAG da el volumen de la cavidad
    # correspondiente al gajo; dividir por SECTOR_FRACTION recupera el total.
    inner_volume_form = (-(1/3) * ufl.dot(X + u, cofF * N) * ds(INNER_TAG))

    # El dof de gauge en el polo fija una traslacion axial arbitraria. Para que
    # el campo guardado tenga el mismo centro geometrico que el modelo completo,
    # se recentra SOLO el campo de salida usando el centroide de la superficie
    # externa deformada. Restar una traslacion rigida no cambia F ni las tensiones.
    current_area_density = ufl.sqrt(ufl.dot(cofF * N, cofF * N))
    outer_area_form = current_area_density * ds(OUTER_TAG)
    outer_first_moment_z_form = (X[2] + u[2]) * current_area_density * ds(OUTER_TAG)
    z_recenter = fem.Constant(mesh, default_scalar_type(0.0))
    u_centered = ufl.as_vector((u[0], u[1], u[2] - z_recenter))

    pressures = np.linspace(P_EXT, P_g_max, N_LOAD_STEPS)
    mean_J_values: list[float] = []
    rms_J_values: list[float] = []
    inner_volumes: list[float] = []
    iterations: list[int] = []

    V_out = fem.functionspace(mesh, ("Lagrange", 1, (3,)))
    u_out = fem.Function(V_out, name="displacement")
    u_expression = fem.Expression(u_centered, V_out.element.interpolation_points)

    with io.XDMFFile(comm, str(xdmf_path), "w") as xdmf:
        xdmf.write_mesh(mesh)

        for k, pressure_value in enumerate(pressures, start=1):
            p_inner.value = PETSc.ScalarType(pressure_value)
            # El estado convergido anterior sirve como inicio del siguiente paso.
            problem.solve()

            reason = problem.solver.getConvergedReason()
            if reason <= 0:
                raise RuntimeError(
                    f"SNES no convergio en el incremento {k}; "
                    f"converged reason={reason}."
                )

            w.x.scatter_forward()
            p_s.x.scatter_forward()

            mean_J = global_integral(mesh, mean_J_form) / volume_0
            rms_J = np.sqrt(global_integral(mesh, rms_J_form) / volume_0)
            inner_volume_gajo = global_integral(mesh, inner_volume_form)
            inner_volume = inner_volume_gajo / SECTOR_FRACTION

            outer_area = global_integral(mesh, outer_area_form)
            outer_first_moment_z = global_integral(mesh, outer_first_moment_z_form)
            z_recenter.value = PETSc.ScalarType(outer_first_moment_z / outer_area)

            n_iter = int(problem.solver.getIterationNumber())

            mean_J_values.append(mean_J)
            rms_J_values.append(rms_J)
            inner_volumes.append(inner_volume)
            iterations.append(n_iter)

            # Guardar u cartesiano recentrado, no las componentes transformadas w.
            u_out.interpolate(u_expression)
            u_out.x.scatter_forward()

            t_stamp = float(pressure_value)
            xdmf.write_function(u_out, t_stamp)
            xdmf.write_function(p_s, t_stamp)

            if comm.rank == 0:
                print(
                    f"Paso {k:02d}/{len(pressures)} | "
                    f"p_i={pressure_value/98.066:10.3f} cmH2O | "
                    f"V_int={inner_volume*1e9:.3e} muL | "
                    f"media(J)={mean_J:.10f} | "
                    f"RMS(J-1)={rms_J:.3e} | Newton={n_iter}"
                )

    if comm.rank == 0:
        plot_jacobian(pressures, MU, mean_J_values, rms_J_values, OUTPUT_DIR, "curva_P_J_gajo.png")
        plot_P_V(pressures, np.array(inner_volumes), MU, RI, RO, P_EXT, OUTPUT_DIR, "curva_P_Vint_gajo.png")
        

if __name__ == "__main__":
    main()
