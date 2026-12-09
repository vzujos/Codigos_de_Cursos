"""Cascaron esferico hiperelastico e incompresible (DOLFINx 0.11+).

Problema 3D en un dominio anular esferico. Usa:
  * material neo-Hookeano incompresible;
  * formulacion mixta Taylor-Hood P2/P1 para (u, p);
  * presion interna y externa seguidoras (Cauchy) sobre las superficies deformadas;
  * modos rigidos eliminados con seis restricciones integrales;
  * continuation en presion interna y monitorizacion de J = det(F).
"""

from __future__ import annotations

from pathlib import Path

import basix.ufl
import dolfinx.fem.petsc
import numpy as np
import ufl
from dolfinx import default_real_type, default_scalar_type, fem, io
from mpi4py import MPI
from petsc4py import PETSc

from plotting import plot_jacobian, plot_P_V
from utils import (
    INNER_TAG,
    OUTER_TAG,
    create_spherical_shell_mesh,
    global_integral,
)

# PARAMS
RI = 100e-6             # radio interno de referencia [m]
RO = RI + 20e-6         # radio externo de referencia [m]
MU = 10.33e3            # modulo de corte neo-Hookeano [Pa]
P_EXT = 0.0             # presion externa fija [Pa]
P_g_max = 23 * 98.066   # presion interna maxima [Pa]

B = [0, 0, -9.81]  # gravedad [m/s^2]
N_LOAD_STEPS = 10

# Tamaño de elemento. Para resultados cuantitativos, hacer estudio de malla.
MESH_SIZE = 1.8e-5      # [m]; intentar >= 3 elementos a traves del espesor

OUTPUT_DIR = Path("resultados")
OUTPUT_DIR.mkdir(exist_ok=True)
xdmf_path = OUTPUT_DIR / "solution.xdmf"

# -----------------------------------------------------------------------------
# 4. Problema variacional y resolucion
# -----------------------------------------------------------------------------
def main():
    comm = MPI.COMM_WORLD

    mesh, facet_tags = create_spherical_shell_mesh(comm, RI, RO, MESH_SIZE)

    tdim = mesh.topology.dim
    n_cells = mesh.topology.index_map(tdim).size_global
    n_vertices = mesh.geometry.index_map().size_global
    if comm.rank == 0:
        print(f"Malla: {n_cells} tetraedros, {n_vertices} vertices")

    # Taylor-Hood: desplazamiento vectorial P2 y multiplicador de presion P1.
    V = fem.functionspace(mesh, ("Lagrange", 2, (3,)))
    Q = fem.functionspace(mesh, ("Lagrange", 1))

    # Dos espacios globales R^3: multiplicadores de las restricciones de
    # traslacion y rotacion. Un Real tiene un unico vector de dofs global.
    real_element = basix.ufl.real_element(mesh.basix_cell(), value_shape=(3,), dtype=default_real_type)
    R = fem.functionspace(mesh, real_element)

    # MixedFunctionSpace se usa para construir funciones de prueba/prueba
    # y las funciones de ensayo de todos los bloques.
    W = ufl.MixedFunctionSpace(V, Q, R, R)
    v, q, eta_t, eta_r = ufl.TestFunctions(W)
    du, dp, dlam_t, dlam_r = ufl.TrialFunctions(W)

    # Incognitas almacenadas en espacios separados: NonlinearProblem acepta
    # secuencias de funciones y de formas bloqueadas.
    u = fem.Function(V, name="displacement")
    p_s = fem.Function(Q, name="incompressibility_multiplier")
    lam_t = fem.Function(R, name="translation_multiplier")
    lam_r = fem.Function(R, name="rotation_multiplier")

    # Estado inicial: referencia sin deformar. En F=I, p_s=mu+P_EXT produce
    # la tension hidrostatica necesaria para equilibrar la presion comun.
    u.x.array[:] = 0.0
    p_s.x.array[:] = MU + P_EXT
    lam_t.x.array[:] = 0.0
    lam_r.x.array[:] = 0.0
    u.x.scatter_forward()
    p_s.x.scatter_forward()
    lam_t.x.scatter_forward()
    lam_r.x.scatter_forward()

    mu = fem.Constant(mesh, default_scalar_type(MU))
    p_inner = fem.Constant(mesh, default_scalar_type(P_EXT))
    p_outer = fem.Constant(mesh, default_scalar_type(P_EXT))

    # Cinematica total-Lagrangiana.
    X = ufl.SpatialCoordinate(mesh)  # centro geometrico en X=0
    I = ufl.Identity(3)
    F = I + ufl.grad(u)
    J = ufl.det(F)
    cofF = J * ufl.inv(F).T
    N = ufl.FacetNormal(mesh)

    # Neo-Hooke incomprensible: psi = mu/2*(I1-3) - p_s*(J-1).
    P = mu * F - p_s * cofF

    dx = ufl.Measure("dx", mesh, metadata={"quadrature_degree": 5})
    ds = ufl.Measure("ds", mesh, subdomain_data=facet_tags, metadata={"quadrature_degree": 5})

    # Residuo de equilibrio. En la configuracion actual, la traccion de una
    # presion compresiva es t=-p_presion*n. Por Nanson, su forma nominal es
    # -p_presion*cof(F)*N; por eso aparece con signo + en el residuo interno.
    R_u = (
        ufl.inner(P, ufl.grad(v)) * dx
        + p_inner * ufl.dot(cofF * N, v) * ds(INNER_TAG)
        + p_outer * ufl.dot(cofF * N, v) * ds(OUTER_TAG)
    )
    R_u += (
        ufl.dot(lam_t, v) * dx
        + ufl.dot(lam_r, ufl.cross(X, v)) * dx
        )

    # Restriccion local de incomprensibilidad: J=1 en sentido mixto.
    R_p = -q * (J - 1.0) * dx

    # Restricciones integrales: integral(u)=0 e integral(X x u)=0.
    R_t = ufl.dot(eta_t, u) * dx
    R_r = ufl.dot(eta_r, ufl.cross(X, u)) * dx

    residuals = [R_u, R_p, R_t, R_r]
    unknowns = [u, p_s, lam_t, lam_r]
    trial_functions = [du, dp, dlam_t, dlam_r]

    # Jacobiano consistente de Newton, con todos los bloques cruzados.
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
        J=jacobian,
        kind="mpi",
        petsc_options_prefix="spherical_shell_",
        petsc_options=petsc_options,
    )

    # Volumen de referencia y expresiones para la monitorizacion de J y V_int.
    volume_0 = global_integral(mesh, 1.0 * dx)
    mean_J_form = J * dx
    rms_J_form = (J - 1.0) ** 2 * dx
    # Por el teorema de la divergencia sobre la cavidad deformada y la formula de
    # Nanson (N apunta hacia la cavidad por ser normal saliente del solido):
    # V_int = (1/3) int x . n_cav da = -(1/3) int (X + u) . (cof(F)*N) dA.
    inner_volume_form = -(1/3) * ufl.dot(X + u, cofF * N) * ds(INNER_TAG)

    pressures = np.linspace(P_EXT, P_g_max, N_LOAD_STEPS)
    mean_J_values: list[float] = []
    rms_J_values: list[float] = []
    inner_volumes: list[float] = []
    iterations: list[int] = []
    V_out = fem.functionspace(mesh, ("Lagrange", 1, (3,)))
    u_out = fem.Function(V_out, name="displacement")

    with io.XDMFFile(comm, str(xdmf_path), "w") as xdmf:
        xdmf.write_mesh(mesh)

        for k, pressure_value in enumerate(pressures, start=1):
            p_inner.value = PETSc.ScalarType(pressure_value)
            # p_outer se mantiene fijo. El estado convergido anterior es la
            # aproximacion inicial del siguiente incremento de presion.
            problem.solve()

            reason = problem.solver.getConvergedReason()
            if reason <= 0:
                raise RuntimeError(f"SNES no convergio en el incremento {k}; converged reason={reason}.")

            u.x.scatter_forward()
            p_s.x.scatter_forward()
            lam_t.x.scatter_forward()
            lam_r.x.scatter_forward()

            mean_J = global_integral(mesh, mean_J_form) / volume_0
            rms_J = np.sqrt(global_integral(mesh, rms_J_form) / volume_0)
            inner_volume = global_integral(mesh, inner_volume_form)
            n_iter = int(problem.solver.getIterationNumber())

            mean_J_values.append(mean_J)
            rms_J_values.append(rms_J)
            inner_volumes.append(inner_volume)
            iterations.append(n_iter)

            u_out.interpolate(u)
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

    # Guardar resultados y graficar jacobiano y presion vs. volumen interior
    if comm.rank == 0:
        plot_jacobian(pressures, MU, mean_J_values, rms_J_values, OUTPUT_DIR, "curva_P_J.png")
        plot_P_V(pressures, np.array(inner_volumes), MU, RI, RO, P_EXT, OUTPUT_DIR, "curva_P_Vint.png")
        

if __name__ == "__main__":
    main()
