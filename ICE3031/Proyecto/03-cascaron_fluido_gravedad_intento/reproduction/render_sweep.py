import csv
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from config import SectorConfig
from matplotlib.patches import Wedge
from matplotlib.ticker import FormatStrFormatter, MultipleLocator
from PIL import Image
from scipy.optimize import brentq, minimize_scalar

from .cases import LIQUID_FRACTIONS
from .geometry import SavedSector, meridian
from .style import set_plot_style

root, output, frames = map(Path,sys.argv[1:4])
attempts = sys.argv[4:]
frames.mkdir(exist_ok=True)
set_plot_style()

config = SectorConfig()
Ri, Re, mu = config.ri, config.ro, config.mu
beta = Re/Ri
pa_per_cmh2o = 98.066
V0 = 4*np.pi*Ri**3/3

project = Path(__file__).resolve().parents[1]
curve_path = project/"reproduction_results"/"figures"/"inflation-fill-sweep.csv"
with curve_path.open(encoding="utf-8") as stream:
    curve_rows = [row for row in csv.DictReader(stream) if row["dataset"] == "analytical"]
saved_c = np.asarray([float(row["C"]) for row in curve_rows])
saved_pressure_pa = np.asarray([float(row["gas_pressure_pa"]) for row in curve_rows])
order = np.argsort(saved_c)
saved_c = saved_c[order]
saved_pressure_pa = saved_pressure_pa[order]
saved_slope = (saved_pressure_pa[-1]-saved_pressure_pa[-2])/(saved_c[-1]-saved_c[-2])


def pressure(stretch):
    #return scope["pressure_difference"](stretch,beta,mu)
    if stretch <= saved_c[-1]:
        return np.interp(stretch, saved_c, saved_pressure_pa)
    return saved_pressure_pa[-1] + saved_slope*(stretch-saved_c[-1])


def read_case(attempt, name):
    directory = root/attempt/name
    if not (directory/"load.csv").exists():
        return []
    with (directory/"load.csv").open() as stream:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(stream)]


def levels_from(path):
    matches = re.findall(r"(?m)^meniscus (\S+) (\S+) (\S+)\nrecenter (\S+)\n\{'pressure_pa': ([^,]+),", path.read_text(encoding="utf-8"))
    return {float(p):1e6*(float(z)-float(center)) for _,z,_,center,p in matches}


fills = LIQUID_FRACTIONS
extra_fills = tuple(fill for fill in (10,35) if any(read_case(attempt,f"fill{fill}") for attempt in attempts))
case_names = ("dry", *(f"fill{fill}" for fill in sorted((*fills,*extra_fills))))
data = {}
for case in case_names:
    options = [(attempt,read_case(attempt,case)) for attempt in attempts]
    attempt,records = max(options,key=lambda run:len(run[1]))
    diagnostic = root/attempt/f"{case}.log"
    data[case] = {"attempt":attempt,"rows":{row["pressure_pa"]:row for row in records},
                  "sector":SavedSector(root/attempt/case/"states.h5") if records else None,
                  "levels":levels_from(diagnostic) if records else {}}
    print(f"{case}: {len(records)} accepted points from {attempt}")

dry = data["dry"]
pressures = sorted(dry["rows"])
loads = pressures[3:]
assert len(pressures)==10 and len(loads)==7
for case in case_names[1:]:
    candidate = data[case]
    if candidate["sector"]:
        np.testing.assert_array_equal(candidate["sector"].x,dry["sector"].x)
        np.testing.assert_array_equal(candidate["sector"].tets,dry["sector"].tets)
    #assert all(p in loads for p in candidate["rows"])
    assert all(p in candidate["levels"] for p in candidate["rows"])

peak = minimize_scalar(lambda c:-pressure(c),bounds=(1,2.5),method="bounded").x
assert pressure(peak)>pressures[-1]
analytic = {p:brentq(lambda c:pressure(c)-p,1,peak) if p else 1 for p in pressures}
curve_c = np.linspace(1,analytic[pressures[-1]],241)
curve_p = [pressure(c)/pa_per_cmh2o for c in curve_c]


faces = {"analytic":"#e9eef2",
         "dry":"#dbf0f1",
         "fill0.25":"#f7e6df",
         "fill0.5":"#f1e5f4",
         "fill0.75":"#e4ecf9",
         "fill0.85":"#e9edda",
         "fill0.1":"#556912",
         "fill0.35":"#3861bb"}

cmap = matplotlib.colormaps['Blues_r']
cmap_faces = matplotlib.colormaps['Blues_r']
colors = cmap(np.linspace(0, 1, len(fills)+2))
colors_faces = cmap_faces(np.linspace(0, 1, len(fills)+2))

_case_names = ("analytic", "dry", *(f"fill{fill}" for fill in sorted((*fills,*extra_fills))))
colors = {name:colors[i] for i, name in enumerate(_case_names)}
faces = {name:colors_faces[i] for i, name in enumerate(_case_names)}


def cavity_ratio(run,p):
    return run["rows"][p]["cavity_m3"]/V0


def label_case(case):
    fill = case.removeprefix("fill")
    if case=="dry":
        return f"0% fluid"
    fill = int(100*float(fill))
    if not data[case]["rows"]:
        return f"{fill}% fluid (no converged)"
    return f"{fill}% fluid"


def plot_curves():
    fig,ax = plt.subplots(figsize=(8.6,5.75))

    ax.plot(curve_p,curve_c**3,"--",color=colors["analytic"],lw=1.5,label="Analytical")
    for name in case_names:
        case = data[name]
        joints = [(cavity_ratio(case,p),p/pa_per_cmh2o) if p in case["rows"] else (np.nan,np.nan)
                  for p in pressures]
        x,y = np.asarray(joints).T
        if case["rows"]:
            ax.plot(y,x,"o-",ms=4,lw=1.25,color=colors[name],label=label_case(name))
        else:
            ax.plot([],[],linestyle="none",color=colors[name],label=label_case(name))

    observed = [cavity_ratio(data[n],p) for n in case_names for p in data[n]["rows"]]
    ax.set(ylim=(min(min(observed)-.02,.98),max(max(observed),analytic[pressures[-1]]**3)+.022),
           xlim=(-.55,24.3),
           ylabel=r"Volumen interno $V/V_0$ [-]",
           xlabel=r"Presión $\Delta p}$ [cmH$_2$O]")
    ax.xaxis.set_major_locator(MultipleLocator(5))
    ax.grid(True,color="#e6ecf0",lw=.6)

    right = ax.secondary_yaxis("right",functions=(lambda volume_ratio:V0*volume_ratio*1e9,lambda volume_uL:volume_uL/(V0*1e9)))
    right.set_ylabel(r"Volumen interno $V_{\mathrm{int}}$ [$\mu$L]")
    right.yaxis.set_major_locator(MultipleLocator(.001))
    right.yaxis.set_major_formatter(FormatStrFormatter("%.3f"))

    top = ax.secondary_xaxis("top",functions=(lambda y:y*pa_per_cmh2o/mu,lambda r:r*mu/pa_per_cmh2o))
    top.set_xlabel(r"Presión $\Delta p/\mu$ [-]")
    top.xaxis.set_major_locator(MultipleLocator(.05))

    handles,labels = ax.get_legend_handles_labels()
    ax.legend(handles,labels,loc="upper center", ncol=3,frameon=False,fontsize=8.3,columnspacing=1.4)
    return fig


def sections(p):
    fig = plt.figure(figsize=(8.1,6.8))
    grid = fig.add_gridspec(3, 4)
    fig.suptitle(f"{p/pa_per_cmh2o:.2f} cmH₂O")
    for i,key in enumerate(_case_names):
        row,col = i//4, i%4
        ax=fig.add_subplot(grid[row,col])
        case_title = "Analytical" if key=="analytic" else label_case(key)
        ax.set_title(case_title,fontsize=11,color=colors[key],pad=4)
        if key == "analytic":
            ci = analytic[p]
            ro = np.cbrt(Re**3 + (ci**3-1)*Ri**3)*1e6
            ri = ci*Ri*1e6
            ax.add_patch(Wedge((0,0),ro,0,360,width=ro-ri,facecolor=faces[key],edgecolor=colors[key],lw=.9))
            ratio = ci**3
        else:
            case = data[key]
            ratio = None
            if p in case["rows"]:
                meridian(ax,case["sector"],p,colors[key],faces[key],case["levels"].get(p))
                ratio = cavity_ratio(case,p)
            else:
                ax.text(.5,.51,"No converged\nstate",transform=ax.transAxes,ha="center",va="center",
                        size=9,color="#65747e",linespacing=1.45)
        if ratio is not None:
            ax.text(.5,.013,rf"$V/V_0 = {ratio:.3f}$",transform=ax.transAxes,ha="center",fontsize=9)
        ax.set(xlim=(-157,157),ylim=(-180,160),aspect="equal")
        ax.set_axis_off()
    return fig


for base,figure in (("curva_P_Vint_gajo_comparacion",plot_curves()),
                    ("inflation-fill-levels",sections(loads[-1]))):
    for suffix in ("png","pdf"):
        figure.savefig(output/f"{base}.{suffix}",dpi=200,facecolor="white")
    plt.close(figure)

for i,p in enumerate(loads):
    for name,fig in (("stacked",sections(p)),):
        fig.savefig(frames/f"{name}-{i:02}.png",dpi=144,facecolor="white")
        plt.close(fig)

images=[Image.open(frames/f"stacked-{i:02}.png").convert("RGB") for i in range(len(loads))]
images[0].save(output/"inflation-fill-stacked.gif",save_all=True,append_images=images[1:],
                duration=[1100]*6+[1900],loop=0,optimize=True)

with (output/"inflation-fill-sweep.csv").open("w",newline="") as stream:
    writer=csv.writer(stream)
    writer.writerow(("fill_initial_pct","dataset","gas_pressure_pa","gas_pressure_cmh2o",
                     "status","V_over_V0","C","cavity_m3","liquid_pressure_pa","solid_mean_J","solid_rms_J_minus_1"))
    for p in pressures:
        writer.writerow(("", "analytical",p,p/pa_per_cmh2o,"analytical",
                         analytic[p]**3,analytic[p],V0*analytic[p]**3,"","",""))
    for name in case_names:
        case=data[name]
        fill=0 if name=="dry" else 10*float(name.removeprefix("fill"))
        for p in (pressures if not fill else loads):
            state=case["rows"].get(p)
            if state:
                v=cavity_ratio(case,p)
                writer.writerow((fill,case["attempt"],p,p/pa_per_cmh2o,"converged",v,np.cbrt(v),state["cavity_m3"],
                                 state["liquid_pressure_pa"] if fill else "",state["mean_J"],state["rms_J_error"]))
            else:
                writer.writerow((fill,case["attempt"],p,p/pa_per_cmh2o,"no converged state","","","","","",""))
