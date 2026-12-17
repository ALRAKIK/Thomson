#!/usr/bin/env python3
"""Before/after benchmark of the Thomson program.

  python3 bench/run_bench.py              # build both versions, run everything
  python3 bench/run_bench.py --no-build   # reuse bench/bin/
  python3 bench/run_bench.py --threads 1 4 8

'before' = the 'main' branch (git archive), built with its own Makefile.
'after'  = the current working tree, built with the current Makefile.
Results: bench/results/results.csv and bench/results/summary.md
Extra link flags (e.g. a non-standard LAPACK): THOMSON_LIBS="-L... -llapack -lblas"
"""
import argparse, csv, os, re, shutil, subprocess, sys, tarfile, io, time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
BIN = os.path.join(HERE, "bin")
RUNS = os.path.join(HERE, "runs")
RES = os.path.join(HERE, "results")


def make(src_dir, out):
    cmd = ["make", "Thomson"]
    if os.environ.get("THOMSON_LIBS"):
        cmd.append("LIBS=" + os.environ["THOMSON_LIBS"])
    subprocess.run(cmd, cwd=src_dir, check=True, stdout=subprocess.DEVNULL)
    shutil.copy2(os.path.join(src_dir, "Thomson"), out)


def build(ref):
    os.makedirs(BIN, exist_ok=True)
    tmp = os.path.join(HERE, "build_before")
    shutil.rmtree(tmp, ignore_errors=True)
    os.makedirs(tmp)
    blob = subprocess.run(["git", "archive", ref, "src", "Makefile"], cwd=ROOT,
                          check=True, stdout=subprocess.PIPE).stdout
    tarfile.open(fileobj=io.BytesIO(blob)).extractall(tmp)
    print(f"building before ({ref}) ...", flush=True)
    make(tmp, os.path.join(BIN, "Thomson_before"))
    shutil.rmtree(tmp, ignore_errors=True)
    print("building after (working tree) ...", flush=True)
    make(ROOT, os.path.join(BIN, "Thomson_after"))


def parse(out):
    txt = open(out).read()
    loops = []                                   # energies printed in the "Loop | Energy | Gradient" table
    on = False
    for line in txt.splitlines():
        if "Loop   |" in line:
            on = True
            continue
        if "final geometry" in line or "Geometry converged" in line:
            on = False
        if on:
            p = line.split()
            if len(p) == 3 and p[0].isdigit():
                loops.append(float(p[1]))
    e0 = float(re.search(r"energy before optimization =\s+([-\d.]+)", txt).group(1))
    e_last, n = (loops[-1] if loops else e0), len(loops)
    m = re.search(r"Geometry converged at\s+([-\d.]+)\s+after\s+(\d+)", txt)
    if m:
        e_last, n = float(m.group(1)), int(m.group(2))
    m0 = re.search(r"you are at the minimum, The energy =\s+([-\d.]+)", txt)
    if m0:
        e_last, n = float(m0.group(1)), 0
    eig = re.search(r"EigenValues of the hessian\s*\n(.*?)____", txt, re.S)
    vals = [float(v) for v in eig.group(1).split()] if eig else []
    neg = sum(1 for v in vals if v < -1e-8)
    return dict(E0=e0, E=e_last, steps=n, neg_eig=neg, min_eig=min(vals) if vals else None,
                first10=loops[:10])


def run(binary, inp, threads):
    tag = f"{os.path.basename(binary)}_{os.path.basename(inp)[:-4]}_T{threads}"
    d = os.path.join(RUNS, tag)
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    shutil.copy2(inp, os.path.join(d, "in.inp"))
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    t = time.perf_counter()
    subprocess.run([binary, "in.inp"], cwd=d, env=env, stdout=subprocess.DEVNULL,
                   stderr=subprocess.DEVNULL)
    wall = time.perf_counter() - t
    r = parse(os.path.join(d, "rand.out"))
    r.update(wall=wall, threads=threads)
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-build", action="store_true")
    ap.add_argument("--ref", default="main", help="git ref for 'before' (default main)")
    ap.add_argument("--threads", type=int, nargs="+", default=None,
                    help="thread counts for 'after' (default: 1 and all cores)")
    ap.add_argument("--only", default="", help="run only inputs whose name contains this")
    a = ap.parse_args()

    subprocess.run([sys.executable, os.path.join(HERE, "make_inputs.py")], check=True)
    if not a.no_build:
        build(a.ref)
    ncpu = os.cpu_count() or 1
    threads = a.threads or sorted({1, ncpu})
    inputs = sorted(f for f in os.listdir(os.path.join(HERE, "inputs")) if a.only in f)
    os.makedirs(RES, exist_ok=True)
    rows = []
    for f in inputs:
        inp = os.path.join(HERE, "inputs", f)
        name = f[:-4]
        jobs = []
        if "_K6" not in name:
            jobs.append(("before", 1))
        jobs += [("after", t) for t in threads]
        for ver, t in jobs:
            r = run(os.path.join(BIN, "Thomson_" + ver), inp, t)
            r.update(input=name, version=ver)
            rows.append(r)
            print(f"{name:16s} {ver:6s} T={t:<3d} steps={r['steps']:<5d} "
                  f"wall={r['wall']:9.3f}s  E={r['E']!r}  neg_eig={r['neg_eig']}", flush=True)
    keys = ["input", "version", "threads", "steps", "wall", "E0", "E", "neg_eig", "min_eig"]
    with open(os.path.join(RES, "results.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: r[k] for k in keys})
    summary(rows, threads)


def summary(rows, threads):
    by = {}
    for r in rows:
        by.setdefault(r["input"], {})[(r["version"], r["threads"])] = r
    tmax = max(threads)
    L = ["# Thomson benchmark: before (main) vs after (this branch)", "",
         f"cores: {os.cpu_count()}  |  'after' threads: {threads}", "",
         "## Timing (fixed number of steps; tol never reached)", "",
         f"| input | steps | before 1T (s) | after 1T (s) | after {tmax}T (s) | speed-up 1T | speed-up {tmax}T | max dE, first 10 steps |",
         "|---|---|---|---|---|---|---|---|"]
    for name, d in by.items():
        if not name.startswith("t"):
            continue
        b = d.get(("before", 1)); a1 = d.get(("after", 1)); an = d.get(("after", tmax))
        fmt = lambda r: f"{r['wall']:.3f}" if r else "-"
        sp = lambda x, y: f"{x['wall']/y['wall']:.1f}x" if x and y else "-"
        de = (f"{max(abs(x - y) for x, y in zip(b['first10'], a1['first10'])):.1e}"
              if b and a1 and b["first10"] else "-")
        L.append(f"| {name} | {(a1 or an)['steps']} | {fmt(b)} | {fmt(a1)} | {fmt(an)} | {sp(b, a1)} | {sp(b, an)} | {de} |")
    L += ["", "The old optimiser (Hessian-CG, no line search) is chaotic from a random start:",
          "both builds agree to ~1e-13 for the first ~20 steps, then round-off differences grow.",
          "So only the first steps are compared, and long runs may end in different minima.",
          "", "## Checks (same answers)", "",
          "| input | E before | E after | steps b/a | negative Hessian eigenvalues b/a |", "|---|---|---|---|---|"]
    for name, d in by.items():
        if not name.startswith("c"):
            continue
        b = d.get(("before", 1)); a = d.get(("after", tmax))
        L.append(f"| {name} | {b['E']:.13f} | {a['E']:.13f} | {b['steps']}/{a['steps']} | {b['neg_eig']}/{a['neg_eig']} |")
    with open(os.path.join(RES, "summary.md"), "w") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
