"""Trace the unchanged 03 equilibrium equations in fully dimensionless variables."""
import csv
import os
import re
import sys
from pathlib import Path

import basix
import numpy as np
import ufl
from dolfinx import fem
from dolfinx.fem.petsc import assign
from petsc4py import PETSc
from scipy.sparse import csr_matrix

root, output = map(Path,sys.argv[1:3])
point = int(sys.argv[3])
from functools import partial

import sector
from config import SectorConfig

from .reproduction.coupling import build_fluid_coupling

original = SectorConfig(fluid_fraction=.25,mesh_size=float(os.environ.get("SHELL_MESH_SIZE","1.8e-5")))
R_i, mu = original.ri, original.mu
config = SectorConfig(ri=1.0,ro=original.ro/R_i,mu=1,
                      B=tuple(b*R_i/mu for b in original.B),rho=original.rho,
                      p_ext=original.p_ext/mu,p_g_max=original.p_g_max/mu,mesh_size=original.mesh_size/R_i,
                      n_load_steps=original.n_load_steps,sector_fraction=original.sector_fraction,
                      gamma_fg=original.gamma_fg/(mu*R_i),gamma_fs=original.gamma_fs/(mu*R_i),
                      gamma_sg=original.gamma_sg/(mu*R_i),fluid_fraction=original.fluid_fraction)

# Scale the exact matched sector and its tagged facets after mesh generation.
create = sector.create_spherical_shell_sector_mesh


def dimensionless_sector(comm,ri,ro,angle,size):
    mesh, tags = create(comm,ri*R_i,ro*R_i,angle,size*R_i)
    mesh.geometry.x[:] /= R_i
    return mesh,tags


case = sector.build_sector_problem(
    config,
    mesh_factory=dimensionless_sector,
    coupling_factory=partial(build_fluid_coupling,contact_width=.09),
)
fluid = case.fluid_coupling
problem = case.problem
solver = problem.solver
solver.setTolerances(rtol=1e-9,atol=1e-11,max_it=80)
u_dof_count = problem.u[0].x.array.size
gp = np.linspace(original.p_ext,original.p_g_max,original.n_load_steps)[point]
V0 = 4*np.pi/3
fluid.p_g.value = gp/mu
output.mkdir(exist_ok=True)
sample_points, _ = basix.make_quadrature(case.mesh.basix_cell(),5)
transform = sector.displacement_transform(2*np.pi*config.sector_fraction)
J = fem.Expression(ufl.det(ufl.Identity(3)+ufl.grad(ufl.dot(transform,problem.u[0]))),sample_points)
cells = np.arange(case.mesh.topology.index_map(3).size_local,dtype=np.int32)


def snap():
    return [f.x.array.copy() for f in problem.u]


def restore(data):
    for value, f in zip(data,problem.u):
        f.x.array[:] = value
    case.sync_solution()


def residual_blocks():
    assign(problem.u,problem.x)
    solver.computeFunction(problem.x,problem.b)
    b = problem.b.getArray(readonly=True)
    return np.linalg.norm(b[:u_dof_count]),np.linalg.norm(b[u_dof_count:])


def jacobian_blocks():
    assign(problem.u,problem.x)
    solver.computeJacobian(problem.x,problem.A,problem.A)
    offsets,col,values = problem.A.getValuesCSR()
    A = csr_matrix((values,col,offsets),shape=problem.A.getSize())
    k = u_dof_count
    parts = [A[:k,:k],A[:k,k:],A[k:,:k],A[k:,k:]]
    nd = [np.linalg.norm(part.data) for part in parts]
    rows = [1/(mu*R_i**2),1/R_i**3]
    cols = [R_i,mu]
    return {"A_nd":nd,"A_SI":[nd[2*i+j]/(rows[i]*cols[j]) for i in range(2) for j in range(2)]}


def mechanics(z,p,initial):
    restore(initial)
    fluid.set_fluid_state(p,z)
    problem.solve()
    case.sync_solution()
    volume,radius,liquid,target = fluid.probe(z)
    return p-target,(volume,radius,liquid,target),snap()


def equilibrium(z,p,initial):
    error,info,state = mechanics(z,p,initial)
    slope = np.nan
    for _ in range(16):
        if abs(error)<2e-9:
            return p,info,state,error,slope
        step = 2e-5
        try:
            offset,_,_ = mechanics(z,p+step,state)
            slope = (offset-error)/step
        except (PETSc.Error,RuntimeError,ValueError):
            offset,_,_ = mechanics(z,p-step,state)
            slope = (error-offset)/step
        if abs(slope)<1e-7:
            raise RuntimeError("Capillary-pressure derivative is nearly singular")
        delta = np.clip(-error/slope,-.045,.045)
        for reduction in range(8):
            candidate = p + delta*0.5**reduction
            try:
                result,new_info,new_state = mechanics(z,candidate,state)
            except (PETSc.Error,RuntimeError,ValueError):
                continue
            if abs(result)<abs(error):
                p,error,info,state = candidate,result,new_info,new_state
                break
        else:
            raise RuntimeError(f"Capillary-pressure correction stalled, residual={error:.6g}")
    raise RuntimeError("Capillary-pressure correction exceeded its iteration limit")


# The rigid probe checks geometric volume availability, independently of mechanics.
initial = snap()
volume,radius,_,_ = fluid.probe(0)
reference_fills = np.array([fluid.probe(z)[2]/V0 for z in np.linspace(-.998*radius,.998*radius,241)])
print(f"rigid liquid fraction range [{reference_fills.min():.7g}, {reference_fills.max():.7g}] "
      f"cavity/V0={volume/V0:.7g}",flush=True)
seed = root/os.environ.get("SHELL_AUDIT_SEED","fill-seed")
log = seed.with_suffix(".log").read_text()
pattern = r"(?m)^meniscus (\S+) (\S+) (\S+)\nrecenter (\S+)\n\{'pressure_pa': ([^,]+),"
seeds={float(p):(float(pf),float(z)) for pf,z,r,center,p in re.findall(pattern,log)}
p,z=seeds[gp]
p,z=p/mu,z/R_i
with np.load(seed/f"coefficients-{gp:.9f}.npz") as f:
    restore([f["arr_0"]/R_i,f["arr_1"]/mu])
initial = snap()
p,info,state,error,slope = equilibrium(z,p,initial)
seed_liquid = info[2]/V0
if abs(seed_liquid-.25)>1e-5:
    raise RuntimeError(f"Nondimensional equivalent of the seed gives {seed_liquid:.7g}")
restore(state)
block_sizes = jacobian_blocks()
perturbed = [state[0]*1.01,state[1]+.01]
restore(perturbed)
fluid.set_fluid_state(p,z)
force,volume_resid = residual_blocks()
print(f"perturbation blocks nd=[{force:.6g}, {volume_resid:.6g}]; "
      f"SI=[{force*mu*R_i**2:.6g} N, {volume_resid*R_i**3:.6g} m^3]",flush=True)
print(f"Jacobian Frobenius block norms {block_sizes}",flush=True)

columns = ("gas_pressure_pa","height_over_Ri","liquid_pressure_pa","liquid_fraction_of_V0",
           "cavity_over_V0","liquid_fraction_of_cavity","min_J_sample","max_J_sample",
           "force_residual_nd","incompressibility_residual_nd","laplace_residual_nd",
           "pressure_residual_slope")
with (output/"branch.csv").open("w",newline="") as stream:
    writer=csv.DictWriter(stream,fieldnames=columns)
    writer.writeheader()
    step=0.018
    for index in range(160):
        restore(state)
        fluid.set_fluid_state(p,z)
        force,volume_resid=residual_blocks()
        deformations=J.eval(case.mesh,cells)
        min_J=float(np.min(deformations))
        max_J=float(np.max(deformations))
        volume,radius,liquid,_=info
        row={"gas_pressure_pa": gp,"height_over_Ri": z,"liquid_pressure_pa": p*mu,
                 "liquid_fraction_of_V0": liquid/V0,"cavity_over_V0": volume/V0,
                 "liquid_fraction_of_cavity": liquid/volume,"min_J_sample": min_J,"max_J_sample": max_J,
                 "force_residual_nd": force,"incompressibility_residual_nd": volume_resid,
                 "laplace_residual_nd": error,"pressure_residual_slope": slope}
        writer.writerow(row)
        stream.flush()
        print(f"z/Ri={z:.6g} Vf/V0={liquid/V0:.6g} Vf/Vcav={liquid/volume:.6g} "
              f"minJ={min_J:.6g} terms=[{force:.1e},{volume_resid:.1e},{error:.1e}]",flush=True)
        if min_J <= 0 or not np.isfinite(min_J):
            print("Stopped at nonpositive sampled deformation determinant",flush=True)
            break
        if liquid>=volume or liquid<=0:
            print("Stopped at nonphysical phase volume",flush=True)
            break
        if liquid/V0>=0.87:
            print("Traced through both requested fractions",flush=True)
            break
        while step>=1.5e-4:
            next_z=z+step
            try:
                next_p,next_info,next_state,next_error,next_slope=equilibrium(next_z,p,state)
            except (PETSc.Error,RuntimeError,ValueError) as exc:
                print(f"height retry from {z:.6g}, dz={step:.6g}: {exc}",flush=True)
                step*=0.5
            else:
                z,p,info,state,error,slope=next_z,next_p,next_info,next_state,next_error,next_slope
                step=min(0.022,step*1.35)
                break
        else:
            print(f"Height continuation stopped at z/Ri={z:.8g}",flush=True)
            break
