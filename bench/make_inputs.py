#!/usr/bin/env python3
"""Write the benchmark inputs into bench/inputs/ (fixed seeds: same start for every build).

  timing runs : random start, fixed number of steps (tol = 1e-30 is never reached),
                so 'before' and 'after' do exactly the same amount of work
  check runs  : lattices with itermax = 0 (energy + Hessian only) and short optimisations,
                to compare energies between the builds
"""
import os, random

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "inputs")
TWO_PI = "6.283185307179586"


def write(name, dim, coords, tol, itermax, order=None, box=None):
    box = box or (TWO_PI,) * 3
    lines = [f"{dim}\t# Dimension", f"{len(coords)}\t# Number of electron",
             f"{tol}\t# The tolerance", f"{itermax}\t# The maximum number of iteration",
             "box:  " + "  ".join(box), "multiply"]
    if order:
        lines.append(f"order {order}")
    lines.append("geometry")
    for i, c in enumerate(coords, 1):
        lines.append(f"{i:5d}  " + "  ".join(f"{x:.15f}" for x in c))
    with open(os.path.join(OUT, name + ".inp"), "w") as f:
        f.write("\n".join(lines) + "\n")


def rand(n, dim, seed):
    r = random.Random(seed)
    return [[r.random() for _ in range(dim)] for _ in range(n)]


def cubic(n, basis):
    pts = []
    for i in range(n):
        for j in range(n):
            for k in range(n):
                for b in basis:
                    pts.append([(i + b[0]) / n, (j + b[1]) / n, (k + b[2]) / n])
    return pts


def main():
    os.makedirs(OUT, exist_ok=True)
    steps = 200
    # ---- timing: random 3D and 2D, K = 1 (both builds) ----
    for n in (64, 128, 256, 512):
        write(f"t3d_N{n:04d}_K1", 3, rand(n, 3, 1000 + n), "1e-30", steps)
    for n in (100, 400):
        write(f"t2d_N{n:04d}_K1", 2, rand(n, 2, 2000 + n), "1e-30", steps)
    # ---- timing: K = 6 (new build only: the old code has no 'order' keyword) ----
    for n in (128, 512):
        write(f"t3d_N{n:04d}_K6", 3, rand(n, 3, 1000 + n), "1e-30", steps, order=6)
    # ---- checks: lattices, energy + Hessian only ----
    write("c_bcc_N0128", 3, cubic(4, [(0, 0, 0), (0.5, 0.5, 0.5)]), "1e-8", 0)
    write("c_fcc_N0256", 3, cubic(4, [(0, 0, 0), (0.5, 0.5, 0), (0.5, 0, 0.5), (0, 0.5, 0.5)]), "1e-8", 0)
    write("c_sc_N0216", 3, cubic(6, [(0, 0, 0)]), "1e-8", 0)
    # ---- checks: full optimisation from a fixed random start ----
    write("c_opt3d_N0032", 3, rand(32, 3, 7), "1e-8", 10000)
    write("c_opt2d_N0030", 2, rand(30, 2, 8), "1e-8", 10000)
    print("inputs written to", OUT)


if __name__ == "__main__":
    main()
