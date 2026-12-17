"""Parallel replay, dimensionless audit, and figures for the 03 sector."""
import argparse
import csv
import os
from pathlib import Path
import shutil
import subprocess
import sys
from .cases import LIQUID_FRACTIONS, fraction_group, fraction_name


PROJECT = Path(__file__).resolve().parents[1]
REFERENCE = PROJECT/"reproduction_results"/"runs"
THREADS = {"OPENBLAS_NUM_THREADS":"1","OMP_NUM_THREADS":"1","MKL_NUM_THREADS":"1"}


def _parallel(python, jobs):
    """Spawn every job before waiting. Keep each case's console output."""
    processes=[]
    try:
        for label,module,args,log,extra_env in jobs:
            log.parent.mkdir(parents=True,exist_ok=True)
            with log.open("w",encoding="utf-8") as stream:
                process=subprocess.Popen([python,"-u","-m",module,*map(str,args)],
                                         cwd=PROJECT,stdout=stream,stderr=subprocess.STDOUT,
                                         env={**os.environ,**THREADS,**extra_env})
            processes.append((label,process,log))
            print(f"Started {label} (PID {process.pid})",flush=True)
        results={}
        for label,process,log in processes:
            code=process.wait()
            results[label]=code
            print(f"{label}: exit {code} · {log}",flush=True)
        return results
    except BaseException:
        for _,process,_ in processes:
            if process.poll() is None:
                process.terminate()
        for _,process,_ in processes:
            process.wait()
        raise


def _case_job(output, group, name, options):
    directory=Path(output).resolve()/group
    return name,"reproduction.solve_case",[directory/name,*options],directory/f"{name}.log",{}


def run_sweep(output, python=sys.executable, cases=None):
    """Run the matched dry/fill cases concurrently."""
    selected={"dry":("fill-sweep",["--fill","0"])}
    for fraction in LIQUID_FRACTIONS:
        name=fraction_name(fraction)
        options=["--fill",f".{fraction:02d}" if fraction < 10 else str(fraction/100),
                 "--start","1","--balanced"]
        if fraction in (40,50,60,70,75,80):
            options += ["--descending","--startup","fraction"]
        elif fraction in (1,5):
            options += ["--startup","fraction"]
        elif fraction == 25:
            options=["--fill",".25","--start","1"]
        selected[name]=(fraction_group(fraction),options)
    names=list(selected) if cases is None else cases
    return _parallel(python,[_case_job(output,selected[name][0],name,selected[name][1]) for name in names])


def run_seeds(output, python=sys.executable):
    """Regenerate the two SI checkpoints used in the dimensionless test."""
    coarse=["--fill",".25","--start","3","--balanced","--save-coefficients"]
    refined=["--fill",".25","--start","9","--balanced","--save-coefficients",
             "--startup","fraction","--mesh-size","12e-6","--contact-width","9e-6"]
    # Seed folders sit directly in the run directory so the audit finds their logs.
    return _parallel(python,[_case_job(output,"",name,options)
                             for name,options in (("fill-seed",coarse),("nd-refined-seed",refined))])


def run_audit(output, python=sys.executable, seeds=REFERENCE, points=range(3,10), refined=True):
    """Trace the liquid-volume branch with nondimensional fields, using SI checkpoints."""
    directory=Path(output).resolve()
    seeds=Path(seeds).resolve()
    jobs=[]
    for point in points:
        name=f"nd-branch-{point}"
        jobs.append((name,"reproduction.branch_audit",[directory,directory/name,point],
                     directory/f"{name}.log",{"SHELL_AUDIT_SEED":str(seeds/"fill-seed")}))
    if refined:
        name="nd-refined-branch"
        jobs.append((name,"reproduction.branch_audit",[directory,directory/name,9],
                     directory/f"{name}.log",{"SHELL_AUDIT_SEED":str(seeds/"nd-refined-seed"),
                                                "SHELL_MESH_SIZE":"1.2e-5"}))
    return _parallel(python,jobs)


def read_rows(path):
    with Path(path).open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def render(runs,output,kind="all"):
    """Regenerate plots and GIFs from a saved or freshly calculated set of runs."""
    runs,output=Path(runs).resolve(),Path(output).resolve()
    output.mkdir(parents=True,exist_ok=True)
    frames=output/"frames"
    if kind in ("all","sweep"):
        subprocess.run([sys.executable,"-m","reproduction.render_sweep",str(runs),str(output),str(frames),
                        "fill-sweep","fill-fraction-high","fill-additional"],
                       cwd=PROJECT,env={**os.environ,**THREADS},check=True)
        ffmpeg=shutil.which("ffmpeg")
        if ffmpeg:
            label="stacked"
            stem=f"inflation-fill-{label}"
            subprocess.run([ffmpeg,"-hide_banner","-loglevel","error","-y","-ignore_loop","1",
                            "-i",str(output/f"{stem}.gif"),"-vf","fps=24,pad=ceil(iw/2)*2:ceil(ih/2)*2",
                            "-c:v","libx264","-crf","18","-pix_fmt","yuv420p","-movflags","+faststart",
                            str(output/f"{stem}.mp4")],check=True)
    if kind in ("all","audit"):
        subprocess.run([sys.executable,"-m","reproduction.render_audit",str(runs),str(output)],
                       cwd=PROJECT,env={**os.environ,**THREADS},check=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest="command",required=True)
    for name in ("sweep","seeds","audit"):
        command=sub.add_parser(name)
        command.add_argument("--python",default=sys.executable,help="Python executable with DOLFINx and MUMPS")
        command.add_argument("--output",type=Path,default=PROJECT/"new_runs")
        if name=="sweep":
            command.add_argument("--cases",nargs="+",
                                 choices=("dry",*(fraction_name(fraction) for fraction in LIQUID_FRACTIONS)))
        if name=="audit":
            command.add_argument("--seeds",type=Path,default=REFERENCE)
            command.add_argument("--points",nargs="+",type=int,choices=range(3,10),default=range(3,10))
            command.add_argument("--coarse-only",action="store_true")
    figures=sub.add_parser("render")
    figures.add_argument("--runs",type=Path,default=REFERENCE)
    figures.add_argument("--output",type=Path,default=PROJECT/"new_figures")
    figures.add_argument("--kind",choices=("all","sweep","audit"),default="all")
    args=parser.parse_args()
    if args.command=="render":
        render(args.runs,args.output,args.kind)
    elif args.command=="sweep":
        run_sweep(args.output,args.python,args.cases)
    elif args.command=="seeds":
        run_seeds(args.output,args.python)
    else:
        run_audit(args.output,args.python,args.seeds,args.points,not args.coarse_only)


if __name__=="__main__":
    main()
