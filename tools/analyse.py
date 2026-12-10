#!/usr/bin/env python3
"""Turn a timings CSV into the speedup and efficiency tables.

Each configuration is run several times; the BEST time is used, because the
slow runs are measuring the operating system and other processes rather than
the solver. Speedup is always against the sequential version on the same grid:

    S(p) = T1 / Tp        E(p) = S(p) / p

Writes analysis.md and, if matplotlib is installed, scaling_2048x2048.png and
problem_size.png. With no output folder they go to results/ and figures/plots/;
give a folder as the second argument to keep a machine's results together:

    python3 tools/analyse.py results/timings.csv
    python3 tools/analyse.py results/i5-13G/timings.csv results/i5-13G
"""
import csv, sys, os
from collections import defaultdict

def load(path):
    with open(path) as f:
        return [r for r in csv.DictReader(f)]

def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "results/timings.csv"
    OUT = sys.argv[2] if len(sys.argv) > 2 else None
    if not os.path.exists(path):
        sys.exit(f"no such file: {path}\nrun  make bench  first")
    rows = load(path)
    for r in rows:
        for k in ("total_s", "compute_s", "comm_s", "maxdiff", "mlups"):
            r[k] = float(r[k])
        for k in ("procs", "threads", "nx", "ny", "steps"):
            r[k] = int(r[k])

    # group by grid size, then by (version, procs, threads, tag) -> best time
    grids = defaultdict(list)
    for r in rows:
        grids[(r["nx"], r["ny"], r["steps"])].append(r)

    out = ["# Scaling results", ""]
    for (nx, ny, steps), rs in sorted(grids.items()):
        best = {}
        for r in rs:
            key = (r["version"], r["procs"], r["threads"], r["tag"])
            if key not in best or r["total_s"] < best[key]["total_s"]:
                best[key] = r
        seq = [v for k, v in best.items() if k[0] == "seq"]
        if not seq:
            out += [f"## {nx} x {ny}, {steps} steps", "",
                    "_no sequential baseline for this grid; speedup cannot be computed_", ""]
            continue
        T1 = min(v["total_s"] for v in seq)

        # Spread between repeats of the same configuration. On a shared machine
        # this is the noise floor: any speedup difference smaller than it is
        # not a result.
        spread = []
        reps = defaultdict(list)
        for r in rs:
            reps[(r["version"], r["procs"], r["threads"], r["tag"])].append(r["total_s"])
        for k, v in reps.items():
            if len(v) > 1 and min(v) > 0:
                spread.append((max(v) - min(v)) / min(v))
        worst = max(spread) * 100 if spread else 0.0
        median = sorted(spread)[len(spread)//2] * 100 if spread else 0.0

        out += [f"## {nx} x {ny}, {steps} steps "
                f"({nx*ny/1e6:.1f} M cells, {nx*ny*steps/1e9:.2f} G cell-updates)", "",
                f"Sequential baseline T1 = **{T1:.4f} s** "
                f"({nx*ny*steps/T1/1e6:.1f} MLUP/s)", "",
                f"Run-to-run spread (max-min)/min: median {median:.0f}%, worst {worst:.0f}%."
                + ("  **The noise floor is larger than most of the differences below; "
                   "treat the ordering as unreliable and re-measure on an idle machine.**"
                   if median > 15 else
                   "  Differences smaller than this are not results."), "",
                "| version | procs | threads | cores | time (s) | compute (s) | comm (s) | comm % | speedup | efficiency | MLUP/s |",
                "|---|---|---|---|---|---|---|---|---|---|---|"]
        def sortkey(item):
            (v, p, t, tag), r = item
            return ({"seq": 0, "omp": 1, "mpi": 2, "hybrid": 3}.get(v, 9), p * t, p, tag)
        main = {k: v for k, v in best.items() if not k[3].startswith("sched_")}
        for (v, p, t, tag), r in sorted(main.items(), key=sortkey):
            cores = p * t
            S = T1 / r["total_s"]
            E = S / cores
            pct = 100.0 * r["comm_s"] / r["total_s"] if r["total_s"] else 0.0
            out.append(f"| {v} | {p} | {t} | {cores} | {r['total_s']:.4f} | "
                       f"{r['compute_s']:.4f} | {r['comm_s']:.4f} | {pct:.1f}% | "
                       f"{S:.2f}x | {E*100:.0f}% | {r['mlups']:.1f} |")
        out.append("")

        sched = {k: v for k, v in best.items() if k[3].startswith("sched_")}
        if sched:
            ref = min((r["total_s"] for k, r in main.items()
                       if k[0] == "omp" and k[2] == max(x[2] for x in main if x[0] == "omp")),
                      default=None)
            out += ["### OpenMP schedule comparison (all at full thread count)", "",
                    "Every row of this grid costs the same, so there is no imbalance for a",
                    "dynamic schedule to correct -- only overhead for it to add.", "",
                    "| schedule | time (s) | vs best |", "|---|---|---|"]
            fastest = min(r["total_s"] for r in sched.values())
            for k, r in sorted(sched.items(), key=lambda i: i[1]["total_s"]):
                name = k[3][len("sched_"):].replace("_", ",")
                out.append(f"| `{name}` | {r['total_s']:.4f} | "
                           f"{r['total_s']/fastest:.2f}x |")
            out.append("")

        # Karp-Flatt: an experimentally determined serial fraction. If e grows
        # with p the loss is overhead, not an inherently serial section.
        kf = [(k, v) for k, v in main.items() if k[0] in ("omp", "mpi") and k[1]*k[2] > 1]
        if kf:
            out += ["### Karp-Flatt serial fraction", "",
                    "`e = (1/S - 1/p) / (1 - 1/p)`. An *e* that stays flat as cores are",
                    "added means a genuinely serial section is the limit; an *e* that",
                    "**grows** with core count means the limit is overhead -- here, memory",
                    "bandwidth -- not serial code.", "",
                    "| version | cores | S | e |", "|---|---|---|---|"]
            for (v, p, t, tag), r in sorted(kf, key=lambda i: (i[0][0], i[0][1]*i[0][2])):
                n = p * t
                S = T1 / r["total_s"]
                e = (1/S - 1/n) / (1 - 1/n)
                out.append(f"| {v} | {n} | {S:.2f}x | {e:.4f} |")
            out.append("")

        corr = [r for r in rs if r["maxdiff"] > 0]
        if corr:
            vals = sorted({f"{r['maxdiff']:.6e}" for r in corr})
            out += [f"Final max change reported: {', '.join(vals)}"
                    + ("  (one value: every version agreed)" if len(vals) == 1
                       else "  **(versions disagree -- investigate)**"), ""]

    os.makedirs("results", exist_ok=True)
    md_dir = OUT or "results"
    png_dir = OUT or "figures/plots"
    os.makedirs(md_dir, exist_ok=True)
    os.makedirs(png_dir, exist_ok=True)
    with open(os.path.join(md_dir, "analysis.md"), "w") as f:
        f.write("\n".join(out) + "\n")
    print("\n".join(out))
    print(f"\nwritten to {os.path.join(md_dir, 'analysis.md')}")

    try:
        plot(grids, png_dir)
        plot_sizes(rows, png_dir)
    except ImportError:
        print("(matplotlib not installed - no graphs; pip install matplotlib)")

def plot(grids, png_dir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    for (nx, ny, steps), rs in sorted(grids.items()):
        if (nx, ny, steps) != (2048, 2048, 500):   # the one scaling figure the report uses
            continue
        best = {}
        for r in rs:
            key = (r["version"], r["procs"] * r["threads"])
            if r["tag"].startswith("sched_"):
                continue
            if key not in best or r["total_s"] < best[key]["total_s"]:
                best[key] = r
        seq = [v for k, v in best.items() if k[0] == "seq"]
        if not seq:
            continue
        T1 = min(v["total_s"] for v in seq)

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))
        for v, label in (("omp", "OpenMP"), ("mpi", "MPI"), ("hybrid", "hybrid")):
            pts = sorted((k[1], T1 / r["total_s"]) for k, r in best.items() if k[0] == v)
            if not pts:
                continue
            xs, ys = zip(*pts)
            ax1.plot(xs, ys, "o-", label=label)
            ax2.plot(xs, [s / x * 100 for x, s in pts], "o-", label=label)
        cores = sorted({k[1] for k in best})
        ax1.plot(cores, cores, "k--", lw=1, label="ideal")
        ax1.set_xlabel("cores"); ax1.set_ylabel("speedup S(p)")
        ax1.set_title(f"Speedup, {nx}x{ny}"); ax1.legend(); ax1.grid(alpha=.3)
        ax2.axhline(100, color="k", ls="--", lw=1)
        ax2.set_xlabel("cores"); ax2.set_ylabel("efficiency E(p)  (%)")
        ax2.set_title(f"Efficiency, {nx}x{ny}"); ax2.legend(); ax2.grid(alpha=.3)
        fig.tight_layout()
        out = os.path.join(png_dir, f"scaling_{nx}x{ny}.png")
        fig.savefig(out, dpi=130)
        plt.close(fig)
        print("graph:", out)

def plot_sizes(rows, png_dir):
    """Efficiency vs problem size at fixed core count -- experiment 6."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from collections import defaultdict

    sized = [r for r in rows if r["tag"].startswith("size_")]
    if not sized:
        return
    best = {}
    for r in sized:
        key = (r["tag"], r["nx"])
        if key not in best or r["total_s"] < best[key]["total_s"]:
            best[key] = r

    series = {"size_omp": ("OpenMP, 8 threads", 8),
              "size_mpi": ("MPI, 4 processes", 4),
              "size_hyb": ("hybrid, 2 proc x 4 thr", 8)}
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))
    for tag, (label, cores) in series.items():
        pts = []
        for (t, nx), r in best.items():
            if t != tag:
                continue
            base = best.get(("size_seq", nx))
            if base:
                S = base["total_s"] / r["total_s"]
                pts.append((nx, S, S / cores * 100))
        if not pts:
            continue
        pts.sort()
        xs = [p[0] for p in pts]
        ax1.plot(xs, [p[1] for p in pts], "o-", label=label)
        ax2.plot(xs, [p[2] for p in pts], "o-", label=label)
    for ax, yl, t in ((ax1, "speedup S(p)", "Speedup vs problem size"),
                      (ax2, "efficiency E(p)  (%)", "Efficiency vs problem size")):
        ax.set_xscale("log", base=2)
        ax.set_xlabel("grid side (cells)")
        ax.set_ylabel(yl); ax.set_title(t)
        ax.grid(alpha=.3); ax.legend(fontsize=8)
    ax1.axhline(1.0, color="k", ls="--", lw=1)
    fig.tight_layout()
    fig.savefig(os.path.join(png_dir, "problem_size.png"), dpi=130)
    plt.close(fig)
    print("graph:", os.path.join(png_dir, "problem_size.png"))


if __name__ == "__main__":
    main()
