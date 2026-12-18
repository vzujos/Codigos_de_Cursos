import ast
import csv
from pathlib import Path
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np

root,output=map(Path,sys.argv[1:3])
from .style import set_plot_style

set_plot_style()
directories=[root/f"nd-branch-{i}" for i in range(3,10)]
if (root/"nd-refined-branch"/"branch.csv").exists():
    directories.append(root/"nd-refined-branch")

fig,(full,detail)=plt.subplots(1,2,figsize=(10.6,4.55),gridspec_kw={"width_ratios":[1.4,1]})
fig.subplots_adjust(left=.078,right=.98,bottom=.18,top=.82,wspace=.27)
fig.text(.078,.94,"Liquid-fill branches in dimensionless variables",fontsize=17)
fig.text(.078,.876,"Solid equilibrium and Young–Laplace pressure balance solved at each meniscus height.",fontsize=9)
audit=[]
raw=[]
blocks=[]
refined_detail=None
for n,directory in enumerate(directories):
    with (directory/"branch.csv").open() as stream:
        data=[{key:float(value) for key,value in item.items()} for item in csv.DictReader(stream)]
    if not data:
        continue
    mesh_size = 748 if directory.name=="nd-refined-branch" else 292
    log=directory.with_suffix(".log").read_text(encoding="utf-8")
    status = next((line for line in log.splitlines()[::-1]
                   if line.startswith(("Height continuation","Stopped at","Traced through"))),"recorded extent")
    status = status.replace("Height continuation sealed","Height continuation stopped")
    for row in data:
        accepted = 0<row["liquid_fraction_of_cavity"]<1 and row["min_J_sample"]>0
        raw.append({"mesh_tetrahedra":mesh_size,"admissible_at_samples":int(accepted),**row})
    terminal=data[-1]
    data=[r for r in data if 0<r["liquid_fraction_of_cavity"]<1 and r["min_J_sample"]>0]
    if not data:
        continue
    maximum=max(data,key=lambda r:r["liquid_fraction_of_V0"])
    audit.append({"mesh_tetrahedra":mesh_size,"gas_overpressure_cmH2O":maximum["gas_pressure_pa"]/98.066,
                  "sampled_max_liquid_fraction_of_V0":maximum["liquid_fraction_of_V0"],
                  "peak_height_over_Ri":maximum["height_over_Ri"],
                  "peak_liquid_fraction_of_cavity":maximum["liquid_fraction_of_cavity"],
                  "peak_min_sampled_J":maximum["min_J_sample"],
                  "force_residual_nd":maximum["force_residual_nd"],
                  "incompressibility_residual_nd":maximum["incompressibility_residual_nd"],
                  "laplace_residual_nd":maximum["laplace_residual_nd"],
                  "terminal_liquid_fraction_of_V0":terminal["liquid_fraction_of_V0"],
                  "terminal_min_sampled_J":terminal["min_J_sample"],"trace_extent":status})
    z=[r["height_over_Ri"] for r in data]
    fill=np.array([r["liquid_fraction_of_V0"] for r in data])*100
    pressure=maximum["gas_pressure_pa"]/98.066
    perturb=re.search(r"perturbation blocks nd=\[(\S+), (\S+)\]; SI=\[(\S+) N, (\S+) m\^3\]",log)
    jacobian=re.search(r"(?m)^Jacobian Frobenius block norms (\{.+\})$",log)
    if perturb and jacobian:
        jacobian_text = re.sub(r"np\.float(?:32|64)?\(([^()]*)\)", r"\1", jacobian[1])
        a=ast.literal_eval(jacobian_text) #a=ast.literal_eval(jacobian[1])
        row={"mesh_tetrahedra":mesh_size,"gas_overpressure_cmH2O":pressure,
             "force_residual_nd":float(perturb[1]),"incompressibility_residual_nd":float(perturb[2]),
             "force_residual_N":float(perturb[3]),"incompressibility_residual_m3":float(perturb[4])}
        for coordinate in ("SI","nd"):
            for key,value in zip(("ww","wp","pw","pp"),a[f"A_{coordinate}"]):
                row[f"A_{key}_{coordinate}_frobenius"]=value
        blocks.append(row)
    color=plt.cm.viridis(.12+.77*min(n,6)/6) if mesh_size==292 else "#b1543d"
    linestyle="-" if mesh_size==292 else "--"
    label=f"{pressure:.2f}" if mesh_size==292 else "23.00 · refined"
    full.plot(z,fill,color=color,lw=1.3,ls=linestyle,label=label)
    full.scatter(maximum["height_over_Ri"], maximum["liquid_fraction_of_V0"]*100,s=15,color=color)
    if mesh_size==748 and terminal["min_J_sample"]<=0:
        full.scatter(terminal["height_over_Ri"],100*terminal["liquid_fraction_of_V0"],
                     s=35,color=color,marker="x",zorder=6)
    if pressure>22.99 and any(.69<=a<=.84 and 71.8<=b<=76 for a,b in zip(z,fill)):
        detail.plot(z,fill,color=color,lw=1.3,marker="o",ms=2.8,ls=linestyle,label=f"{mesh_size} tetrahedra")
        detail.scatter(maximum["height_over_Ri"], maximum["liquid_fraction_of_V0"]*100,s=34,color=color,zorder=4)
    elif mesh_size==748:
        if terminal["min_J_sample"]<=0:
            refined_detail=f"748-cell trace: first sampled inversion at {100*terminal['liquid_fraction_of_V0']:.1f}%"
        else:
            refined_detail=f"748-cell trace recorded through {100*maximum['liquid_fraction_of_V0']:.1f}%"

for y in (75,85):
    full.axhline(y,color="#949da4",lw=.7,ls=":")
    full.text(-.35,y+.7,f"{y}% target",size=8,color="#4f5f67")
detail.axhline(75,color="#949da4",lw=.7,ls=":")
detail.text(.696,75.2,"75% target",size=8,color="#4f5f67")
full.set(xlabel=r"Meniscus height $z_m/R_i$",ylabel=r"Liquid volume $100V_f/V_0$ (%)",
         xlim=(-.37,.86),ylim=(22,89))
detail.set(title="23.00 cmH₂O",xlabel=r"Meniscus height $z_m/R_i$",xlim=(.69,.84),ylim=(71.8,76))
for ax in (full,detail):
    ax.spines[["top","right"]].set_visible(False)
    ax.tick_params(width=.65,length=3)
full.legend(title="Gas pressure (cmH₂O)",loc="lower right",frameon=False,ncol=2,fontsize=7.4)
detail.legend(loc="lower left",frameon=False,fontsize=8)
if refined_detail:
    detail.text(.98,.89,refined_detail,transform=detail.transAxes,ha="right",fontsize=8,color="#92513d")
fig.text(.078,.061,r"$V_0$ is the nominal undeformed cavity volume. Dots mark sampled maxima. The same 9 µm transition width was used on both meshes.",
         fontsize=8.6)
for ext in ("png","pdf"):
    fig.savefig(output/f"inflation-nondimensional-audit.{ext}",dpi=220,facecolor="white")
for name,records in (("inflation-nondimensional-audit.csv",audit),("inflation-nondimensional-traces.csv",raw),
                     ("inflation-residual-block-scales.csv",blocks)):
    with (output/name).open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)
for record in audit:
    print(f"{record['mesh_tetrahedra']} cells · {record['gas_overpressure_cmH2O']:.2f} cmH2O · "
          f"max {100*record['sampled_max_liquid_fraction_of_V0']:.4f}% · "
          f"min J at peak {record['peak_min_sampled_J']:.4f} · {record['trace_extent']}")
