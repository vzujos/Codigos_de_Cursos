import csv
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Wedge
from matplotlib.ticker import FormatStrFormatter, MultipleLocator
from PIL import Image
from scipy.optimize import brentq, minimize_scalar

from config import SectorConfig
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


fills = (25,50,75,85)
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
    assert all(p in loads for p in candidate["rows"])
    assert all(p in candidate["levels"] for p in candidate["rows"])

peak = minimize_scalar(lambda c:-pressure(c),bounds=(1,2.5),method="bounded").x
assert pressure(peak)>pressures[-1]
analytic = {p:brentq(lambda c:pressure(c)-p,1,peak) if p else 1 for p in pressures}
curve_c = np.linspace(1,analytic[pressures[-1]],241)
curve_p = [pressure(c)/pa_per_cmh2o for c in curve_c]

colors = {"analytic":"#394650","dry":"#087e8b","fill25":"#b94c36",
          "fill50":"#8d549c","fill75":"#3a66ac","fill85":"#697d27",
          "fill10":"#556912","fill35":"#3861bb"}
faces = {"analytic":"#e9eef2","dry":"#dbf0f1","fill25":"#f7e6df",
         "fill50":"#f1e5f4","fill75":"#e4ecf9","fill85":"#e9edda"}
markers = {"dry":"o","fill10":"P","fill25":"s","fill35":"X","fill50":"D","fill75":"^","fill85":"v"}
caption = "25%, 50%, 75%, and 85% denote the initial liquid volume divided by the reference cavity volume."


def cavity_ratio(run,p):
    return run["rows"][p]["cavity_m3"]/V0


def label_case(case):
    fill = case.removeprefix("fill")
    if case=="dry":
        return f"0% fluid"
    if not data[case]["rows"]:
        return f"{fill}% fluid (no converged)"
    return f"{fill}% fluid"


def plot_curves(active=None):
    fig,ax = plt.subplots(figsize=(8.6,5.75))
    fig.subplots_adjust(left=.13,right=.86,top=.715 if extra_fills else .735,bottom=.2)
    if active is not None:
        fig.text(.86,.965,f"{active/pa_per_cmh2o:.2f} cmH₂O",ha="right",fontsize=13)
    ax.plot(curve_c**3,curve_p,"--",color=colors["analytic"],lw=1.5,label="Analytical")
    for name in case_names:
        case = data[name]
        joints = [(cavity_ratio(case,p),p/pa_per_cmh2o) if p in case["rows"] else (np.nan,np.nan)
                  for p in pressures]
        x,y = np.asarray(joints).T
        if case["rows"]:
            ax.plot(x,y,marker=markers[name],ms=4,lw=1.25,color=colors[name],label=label_case(name))
        else:
            ax.plot([],[],linestyle="none",color=colors[name],label=label_case(name))
        if active in case["rows"]:
            ax.scatter(cavity_ratio(case,active),active/pa_per_cmh2o,s=38,
                       facecolor="white",edgecolor=colors[name],lw=1.4,zorder=4)
    if active is not None:
        ax.axhline(active/pa_per_cmh2o,lw=.85,color="#a6b1b8",zorder=0)
        ax.scatter(analytic[active]**3,active/pa_per_cmh2o,s=38,
                   facecolor="white",edgecolor=colors["analytic"],lw=1.4,zorder=4)
    observed = [cavity_ratio(data[n],p) for n in case_names for p in data[n]["rows"]]
    ax.set(xlim=(min(min(observed)-.02,.98),max(max(observed),analytic[pressures[-1]]**3)+.022),
           ylim=(-.55,24.3),
           xlabel=r"Volumen interno relativo $V/V_0$ [-]",
           ylabel=r"Presión $p_i-p_{\mathrm{ext}}$ [cmH$_2$O]")
    ax.yaxis.set_major_locator(MultipleLocator(5))
    ax.grid(True,color="#e6ecf0",lw=.6)
    top = ax.secondary_xaxis("top",functions=(lambda volume_ratio:V0*volume_ratio*1e9,lambda volume_uL:volume_uL/(V0*1e9)))
    top.set_xlabel(r"Volumen interno $V_{\mathrm{int}}$ [$\mu$L]")
    top.xaxis.set_major_locator(MultipleLocator(.001))
    top.xaxis.set_major_formatter(FormatStrFormatter("%.3f"))
    right = ax.secondary_yaxis("right",functions=(lambda y:y*pa_per_cmh2o/mu,lambda r:r*mu/pa_per_cmh2o))
    right.set_ylabel(r"Presión $\Delta p/\mu$ [-]")
    right.yaxis.set_major_locator(MultipleLocator(.05))
    handles,labels = ax.get_legend_handles_labels()
    fig.legend(handles,labels,loc="upper center",bbox_to_anchor=(.495,.921), ncol=3,frameon=False,fontsize=8.3,columnspacing=1.4)
    return fig


def sections(p):
    fig = plt.figure(figsize=(8.1,10.0))
    grid = fig.add_gridspec(4,3,left=.16,right=.965,bottom=.075,top=.89,wspace=.08,hspace=.17)
    fig.text(.045,.965,"Inflation by initial liquid fill",size=19)
    fig.text(.955,.965,f"{p/pa_per_cmh2o:.2f} cmH₂O",ha="right",size=15)
    fig.text(.045,.93,r"$V/V_0$ = (current cavity volume) / (reference cavity volume)",size=10)
    for i,fill in enumerate(fills):
        name = f"fill{fill}"
        for col, title in enumerate(("Analytical","FEM without fluid","FEM with fluid")):
            ax=fig.add_subplot(grid[i,col])
            if i == 0:
                ax.set_title(title,fontsize=12,color=colors["analytic" if col!=1 else "dry"],pad=4)
            if col == 0:
                ci = analytic[p]
                ro = np.cbrt(Re**3 + (ci**3-1)*Ri**3)*1e6
                ri = ci*Ri*1e6
                ax.add_patch(Wedge((0,0),ro,0,360,width=ro-ri,facecolor=faces["analytic"],edgecolor=colors["analytic"],lw=.9))
                ratio = ci**3
                ax.text(-.20,.55,f"{fill}%",transform=ax.transAxes,ha="center",va="center",
                        fontsize=14,color=colors[name])
            else:
                key = "dry" if col==1 else name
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
    fig.text(.045,.046,"True-scale meridional sections, mirrored across the axis.",size=9)
    fig.text(.045,.023,caption,size=8)
    fig.text(.955,.046,"Blue dashes mark the computed contact height.",ha="right",size=8.5,color="#216db2")
    return fig



# Lo de abajo si estaba textual en la version desprdenada



for base,figure in (("curva_P_Vint_gajo_comparacion",plot_curves()),
                    ("inflation-fill-levels",sections(loads[-1]))):
    for suffix in ("png","pdf"):
        figure.savefig(output/f"{base}.{suffix}",dpi=200,facecolor="white")
    plt.close(figure)

for i,p in enumerate(loads):
    for name,fig in (("stacked",sections(p)),("stretch",plot_curves(p))):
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
        fill=0 if name=="dry" else int(name.removeprefix("fill"))
        for p in (pressures if not fill else loads):
            state=case["rows"].get(p)
            if state:
                v=cavity_ratio(case,p)
                writer.writerow((fill,case["attempt"],p,p/pa_per_cmh2o,"converged",v,np.cbrt(v),state["cavity_m3"],
                                 state["liquid_pressure_pa"] if fill else "",state["mean_J"],state["rms_J_error"]))
            else:
                writer.writerow((fill,case["attempt"],p,p/pa_per_cmh2o,"no converged state","","","","","",""))
