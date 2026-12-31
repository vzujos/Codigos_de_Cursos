"""Solve one pressure continuation on the folder 03 sector."""
import argparse
import csv
from datetime import UTC, datetime
from functools import partial
from pathlib import Path

import numpy as np
import sector
from config import SectorConfig
from dolfinx.io import XDMFFile
from utils import global_integral

from .coupling import build_fluid_coupling


class FillContinuationConfig(SectorConfig):
    def petsc_options(self):
        options = super().petsc_options()
        options["snes_max_it"] = 80
        return options


def run(args):
    kind = FillContinuationConfig if args.startup=="fraction" else SectorConfig
    config = kind(fluid_fraction=args.fill,mesh_size=args.mesh_size)
    scales = (1/(config.mu*config.ri**2), 1/config.ri**3) if args.balanced else (1,1)
    case = sector.build_sector_problem(
        config,
        coupling_factory=partial(build_fluid_coupling,startup=args.startup,contact_width=args.contact_width),
        residual_scales=scales,
    )
    shell_volume = global_integral(case.mesh,case.volume_0_form)
    names = ("state_index","pressure_pa","cavity_m3","mean_J","rms_J_error","liquid_pressure_pa")
    args.output.mkdir(parents=True,exist_ok=False)
    pressures = np.linspace(config.p_ext,config.p_g_max,config.n_load_steps)[args.start:args.stop]
    if args.cycle:
        pressures = np.concatenate((pressures, pressures[-2::-1]))
    elif args.descending:
        pressures=pressures[::-1]
    with (args.output/"load.csv").open("w",newline="") as stream, \
            XDMFFile(case.mesh.comm,str(args.output/"states.xdmf"),"w") as states:
        writer=csv.DictWriter(stream,fieldnames=names)
        writer.writeheader()
        stream.flush()
        states.write_mesh(case.mesh)
        for state_index, pressure in enumerate(pressures):
            print(f"Solving {pressure:.2f} Pa at {args.fill:.0%} fill",flush=True)
            try:
                if case.solve_load is None:
                    case.p_inner.value=float(pressure)
                    case.problem.solve()
                else:
                    case.solve_load(float(pressure))
            except Exception:
                solver=case.problem.solver
                print(f"Stalled at {pressure:.9g} Pa: SNES reason={solver.getConvergedReason()} "
                      f"iterations={solver.getIterationNumber()} residual={solver.getFunctionNorm():.6g}",
                      flush=True)
                raise
            case.sync_solution()
            values={
                "state_index": state_index,
                "pressure_pa": float(pressure),
                "cavity_m3": global_integral(case.mesh,case.inner_volume_form)*case.volume_scale,
                "mean_J": global_integral(case.mesh,case.mean_J_form)/shell_volume,
                "rms_J_error": np.sqrt(global_integral(case.mesh,case.rms_J_form)/shell_volume),
                "liquid_pressure_pa": case.fluid_pressure() if case.fluid_pressure else np.nan}
            
            if args.save_coefficients:
                coefficient_state = f"state-{state_index:03d}-" if args.cycle else ""
                np.savez(args.output/f"coefficients-{coefficient_state}{pressure:.9f}.npz",
                         *[field.x.array for field in case.problem.u])
            if case.fluid_coupling:
                height=case.fluid_coupling.get_height()
                _,radius,_,_=case.fluid_coupling.probe(height)
                print(f"meniscus {values['liquid_pressure_pa']:.17g} {height:.17g} {radius:.17g}",flush=True)
            case.prepare_output()
            print(f"recenter {case.export_shift():.17g}",flush=True)
            case.write_displacement(states,float(state_index))
            writer.writerow(values)
            stream.flush()
            print(values,flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--fill",type=float,required=True)
    parser.add_argument("--mesh-size",type=float,default=18e-6) # SectorConfig.mesh_size
    parser.add_argument("--contact-width",type=float)
    parser.add_argument("--startup",choices=("ramp","fraction"),default="ramp")
    parser.add_argument("--balanced",action="store_true")
    parser.add_argument("--start",type=int,default=0)
    parser.add_argument("--stop",type=int,default=SectorConfig.n_load_steps)
    direction = parser.add_mutually_exclusive_group()
    direction.add_argument("--descending",action="store_true")
    direction.add_argument("--cycle",action="store_true",help="Ramp pressure up, then back down in one continuous solve")
    parser.add_argument("--save-coefficients",action="store_true")
    args=parser.parse_args()
    if not (0<=args.fill<1 and 0<=args.start<args.stop<=SectorConfig.n_load_steps):
        parser.error("Use 0 <= fill < 1 and 0 <= start < stop <= 10.")
    if args.cycle and args.stop - args.start < 2:
        parser.error("A pressure cycle requires at least two pressure points.")
    print(f"started={datetime.now(UTC).isoformat()}",flush=True)
    status=1
    try:
        run(args)
        status=0
    finally:
        print(f"finished={datetime.now(UTC).isoformat()} exit={status}",flush=True)


if __name__=="__main__":
    main()
