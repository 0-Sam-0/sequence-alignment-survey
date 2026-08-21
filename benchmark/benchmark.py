#!/usr/bin/env python3
"""
benchmark.py — Sequence alignment benchmark (C backend).

1. Compiles alignment_bench.c  (gcc -O2)
2. Runs the binary  →  results/grid_timings.csv
3. Reads CSV  →  numpy arrays
4. Draws the heatmaps, and on request the 3-D rotating GIFs

Usage:
    python benchmark.py                  # benchmark + heatmaps
    python benchmark.py --steps heatmap  # redraw from an existing CSV
    python benchmark.py --steps gif      # the rotating GIFs, opt-in

Requirements:
    gcc in PATH (or configured in _GCC_CANDIDATES)
    pip install numpy matplotlib Pillow
"""

import argparse
import csv
import math
import os
import subprocess
import sys

import numpy as np

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.animation as animation
    from mpl_toolkits.mplot3d import Axes3D  # noqa: F401
except ImportError as exc:
    sys.exit(f"Missing package: {exc}\n  pip install matplotlib Pillow")

_DIR      = os.path.dirname(os.path.abspath(__file__))
_C_SRC    = os.path.join(_DIR, "alignment_bench.c")
_C_BIN    = os.path.join(_DIR, "alignment_bench.exe" if sys.platform == "win32" else "alignment_bench")
_OUTDIR   = os.path.join(_DIR, "results")
_CSV      = os.path.join(_OUTDIR, "grid_timings.csv")
_CSV_DIAG = os.path.join(_OUTDIR, "diagonal_timings.csv")

# ── Scale (must match C's make_scale) ────────────────────────────────────────
def _make_scale() -> np.ndarray:
    pts, base = [], 1
    while base < 1_000_000_000:
        for x in (1, 2, 3, 4, 5, 9):
            pts.append(base * x)
        base *= 10
    pts.append(1_000_000_000)
    return np.array(pts, dtype=int)

SCALE = _make_scale()   # 55 points, 1 → 1 000 000 000

# ── Algorithm metadata ────────────────────────────────────────────────────────
ALGOS = [
    dict(key="nw_lcs",     name="Needleman-Wunsch",             complexity="O(mn)",
         theory=lambda m, n: float(m)*n,       cmap="viridis"),
    dict(key="hirschberg", name="Hirschberg",                   complexity="O(mn)  sp O(m+n)",
         theory=lambda m, n: float(m)*n,       cmap="plasma"),
    dict(key="sw",         name="Smith-Waterman",               complexity="O(mn(m+n))",
         theory=lambda m, n: float(m)*n*(m+n), cmap="inferno"),
]

# ── GCC lookup ────────────────────────────────────────────────────────────────
_GCC_CANDIDATES = [
    "gcc",
    r"C:\mingw\bin\gcc.exe",
    r"C:\mingw64\bin\gcc.exe",
    r"C:\msys64\mingw64\bin\gcc.exe",
    r"C:\msys64\ucrt64\bin\gcc.exe",
]

def _find_gcc() -> str:
    for c in _GCC_CANDIDATES:
        try:
            if subprocess.run([c, "--version"], capture_output=True).returncode == 0:
                return c
        except FileNotFoundError:
            continue
    sys.exit("gcc not found. Add MinGW bin to PATH or update _GCC_CANDIDATES.")

# ── Step 1 – compile ──────────────────────────────────────────────────────────
def compile_c() -> None:
    gcc = _find_gcc()
    print(f"Compiling alignment_bench.c  (using {gcc}) …")
    r = subprocess.run([gcc, "-O2", "-o", _C_BIN, _C_SRC],
                       capture_output=True, text=True)
    if r.returncode != 0:
        print("COMPILATION FAILED:\n" + r.stderr + r.stdout)
        sys.exit(1)
    print("  -> ok")

# ── Step 2 – run C binary ─────────────────────────────────────────────────────
def run_c(diagonal: bool = False, algos: list = None) -> None:
    os.makedirs(_OUTDIR, exist_ok=True)
    out_csv = _CSV_DIAG if diagonal else _CSV
    label   = "diagonal" if diagonal else "2-D grid"
    extra   = ["--diagonal"] if diagonal else []
    if algos:
        for a in algos:
            extra += ["--algo", a["key"]]
    print(f"Running C benchmark  [{label}] …")
    with open(out_csv, "w", newline="") as f:
        r = subprocess.run([_C_BIN] + extra, stdout=f, stderr=sys.stderr, cwd=_DIR)
    if r.returncode != 0:
        print("Benchmark binary failed.")
        sys.exit(1)
    print(f"  -> {out_csv}")

# ── Step 3a – load 2-D CSV ────────────────────────────────────────────────────
def load_csv() -> dict:
    if not os.path.exists(_CSV):
        sys.exit(f"CSV not found: {_CSV}\n  Run the 'bench' step first.")
    N   = len(SCALE)
    idx = {int(v): i for i, v in enumerate(SCALE)}
    res = {a["key"]: np.full((N, N), float("nan")) for a in ALGOS}
    with open(_CSV, newline="") as f:
        for row in csv.DictReader(f):
            key = row["key"]
            m, n = int(row["m"]), int(row["n"])
            t    = row["time_sec"]
            if key in res and m in idx and n in idx:
                res[key][idx[m], idx[n]] = float("nan") if t == "nan" else float(t)
    np.save(os.path.join(_OUTDIR, "scale.npy"), SCALE)
    for a in ALGOS:
        np.save(os.path.join(_OUTDIR, f"{a['key']}.npy"), res[a["key"]])
    return res

# ── Step 3b – load diagonal CSV ───────────────────────────────────────────────
def load_csv_diag() -> dict:
    if not os.path.exists(_CSV_DIAG):
        sys.exit(f"Diagonal CSV not found: {_CSV_DIAG}\n  Run with --diagonal first.")
    idx = {int(v): i for i, v in enumerate(SCALE)}
    res = {a["key"]: np.full(len(SCALE), float("nan")) for a in ALGOS}
    with open(_CSV_DIAG, newline="") as f:
        for row in csv.DictReader(f):
            key = row["key"]
            n   = int(row["n"])
            t   = row["time_sec"]
            if key in res and n in idx:
                res[key][idx[n]] = float("nan") if t == "nan" else float(t)
    return res

# ── Step 4 – 3-D rotating GIF ─────────────────────────────────────────────────
_TICK_VALS = [1, 10, 100, 1_000, 10_000, 100_000, 1_000_000, 1_000_000_000]
_TICK_LOG  = [math.log10(v) for v in _TICK_VALS]
_TICK_LAB  = ["1", "10", "100", "1k", "10k", "100k", "1M", "1B"]

GIF_FPS = 5   # 72 frames / 5 fps = 14.4 s per full rotation

def _save_gif(Z: np.ndarray, title: str, zlabel: str, path: str, cmap: str) -> None:
    log_s  = np.log10(SCALE.astype(float))
    X, Y   = np.meshgrid(log_s, log_s, indexing="ij")
    Z_plot = np.ma.array(Z, mask=np.isnan(Z))

    fig = plt.figure(figsize=(8, 6))
    ax  = fig.add_subplot(111, projection="3d")

    if not bool(Z_plot.mask.all()):
        surf = ax.plot_surface(X, Y, Z_plot, cmap=cmap,
                               alpha=0.88, linewidth=0, antialiased=True)
        fig.colorbar(surf, ax=ax, shrink=0.45, aspect=12, pad=0.1, label=zlabel)

    ax.set_xticks(_TICK_LOG); ax.set_xticklabels(_TICK_LAB, fontsize=7)
    ax.set_yticks(_TICK_LOG); ax.set_yticklabels(_TICK_LAB, fontsize=7)
    ax.set_xlabel("m", labelpad=5)
    ax.set_ylabel("n", labelpad=5)
    ax.set_zlabel(zlabel, labelpad=5)
    ax.set_title(title, fontsize=16)

    def _rotate(frame):
        ax.view_init(elev=25, azim=frame * 5)
        return (fig,)

    ani = animation.FuncAnimation(fig, _rotate, frames=72, interval=50, blit=False)
    ani.save(path, writer="pillow", fps=GIF_FPS, dpi=100)
    plt.close(fig)
    print(f"    -> {os.path.basename(path)}")

def make_gifs(results: dict, algos: list = None) -> None:
    N = len(SCALE)
    for a in (algos or ALGOS):
        key = a["key"]
        print(f"  {a['name']}")
        _save_gif(
            Z      = results[key],
            title  = f"{a['name']}  |  measured",
            zlabel = "seconds",
            path   = os.path.join(_OUTDIR, f"{key}_measured.gif"),
            cmap   = a["cmap"],
        )
        T_th = np.array(
            [[a["theory"](float(SCALE[i]), float(SCALE[j])) for j in range(N)]
             for i in range(N)],
            dtype=float,
        )
        T_th /= T_th.max()
        _save_gif(
            Z      = T_th,
            title  = f"{a['name']}  |  theoretical  {a['complexity']}",
            zlabel = "complexity (normalized)",
            path   = os.path.join(_OUTDIR, f"{key}_theory.gif"),
            cmap   = a["cmap"],
        )

# ── 2-D heatmap (log-log, color = log10 time) ────────────────────────────────
def make_heatmaps(results: dict, algos: list = None) -> None:
    """One shared colormap and one shared colour range across all panels, so the
    four heatmaps can be read against each other when placed side by side."""
    log_s = np.log10(SCALE.astype(float))
    todo  = algos or ALGOS

    logs = {}
    for a in todo:
        Z = results[a["key"]]
        with np.errstate(divide="ignore"):
            logs[a["key"]] = np.where((Z > 0) & ~np.isnan(Z), np.log10(Z), np.nan)
    finite = np.concatenate([L[np.isfinite(L)] for L in logs.values()])
    vmin, vmax = float(finite.min()), float(finite.max())

    for a in todo:
        key = a["key"]
        Zt  = logs[key].T                              # rows=n, cols=m
        masked = np.ma.array(Zt, mask=np.isnan(Zt))

        cmap = plt.get_cmap("viridis").copy()
        cmap.set_bad("lightgray")

        fig, ax = plt.subplots(figsize=(5.2, 4.4))
        im = ax.imshow(
            masked,
            origin="lower", aspect="auto",
            extent=[log_s[0], log_s[-1], log_s[0], log_s[-1]],
            cmap=cmap, vmin=vmin, vmax=vmax,
        )
        cb = fig.colorbar(im, ax=ax)
        cb.set_label("log₁₀(seconds)", fontsize=13)
        cb.ax.tick_params(labelsize=12)
        ax.set_xlabel("m", fontsize=15)
        ax.set_ylabel("n", fontsize=15)
        ax.set_xticks(_TICK_LOG); ax.set_xticklabels(_TICK_LAB, fontsize=11)
        ax.set_yticks(_TICK_LOG); ax.set_yticklabels(_TICK_LAB, fontsize=11)
        ax.set_title(f"{a['name']}  |  measured", fontsize=15)

        path = os.path.join(_OUTDIR, f"{key}_heatmap.png")
        fig.tight_layout()
        fig.savefig(path, dpi=150)
        plt.close(fig)
        print(f"    -> {os.path.basename(path)}")

# ── Diagonal overlaid plot ────────────────────────────────────────────────────
_ALGO_COLORS = {
    "nw_lcs":     ("#2ecc71", "Needleman-Wunsch"),
    "hirschberg": ("#9b59b6", "Hirschberg"),
    "sw":         ("#e74c3c", "Smith-Waterman"),
}

def make_diagonal_plot(res_diag: dict, algos: list = None) -> None:
    fig, ax = plt.subplots(figsize=(9, 6))

    for a in (algos or ALGOS):
        key   = a["key"]
        color, label = _ALGO_COLORS[key]
        times = res_diag[key]
        ns    = SCALE.astype(float)

        mask  = ~np.isnan(times)
        if mask.sum() < 2:
            continue

        ax.plot(ns[mask], times[mask],
                color=color, linewidth=2, marker="o", markersize=3,
                label=f"{label}  [{a['complexity']}]")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("n  (m = n)", fontsize=14)
    ax.set_ylabel("time (seconds)", fontsize=14)
    ax.set_title("Sequence alignment — diagonal benchmark  (m = n)", fontsize=15)
    ax.legend(fontsize=12, loc="upper left")
    ax.tick_params(labelsize=12)
    ax.grid(True, which="both", linestyle="--", alpha=0.4)

    # stop the axis at the largest length actually measured: the scale runs to
    # 1e9, but the budget cuts every algorithm off long before that
    largest = max(SCALE[~np.isnan(res_diag[a["key"]])].max()
                  for a in (algos or ALGOS) if not np.all(np.isnan(res_diag[a["key"]])))
    ax.set_xlim(1, largest * 1.4)

    path = os.path.join(_OUTDIR, "diagonal_comparison.png")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"  -> {os.path.basename(path)}")

# ── Entry point ───────────────────────────────────────────────────────────────
if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Sequence alignment benchmark",
        formatter_class=argparse.RawTextHelpFormatter,
    )
    parser.add_argument("--diagonal", action="store_true",
                        help="Diagonal mode (m=n only, extended range)")
    parser.add_argument("--algo", nargs="+", metavar="KEY",
                        help="Limit to these algorithms (e.g. sw nw_lcs hirschberg)")
    parser.add_argument("--steps", nargs="+", metavar="STEP",
                        help="Steps to run.\n"
                             "  normal mode  : bench  heatmap  [gif]  (default: bench heatmap)\n"
                             "  diagonal mode: bench  plot            (default: both)")
    args = parser.parse_args()

    # ── resolve algos ──────────────────────────────────────────────────────────
    valid_keys = {a["key"] for a in ALGOS}
    if args.algo:
        normalized = [k.replace("-", "_") for k in args.algo]
        unknown = set(normalized) - valid_keys
        if unknown:
            sys.exit(f"Unknown algorithm(s): {unknown}. Valid: {sorted(valid_keys)}")
        algos = [a for a in ALGOS if a["key"] in normalized]
    else:
        algos = None

    # ── resolve steps ──────────────────────────────────────────────────────────
    if args.steps:
        steps = set(args.steps)
    else:
        # the 3-D rotating GIFs are opt-in: they cost minutes and several MB
        # apiece, and nothing in the survey can display an animation
        steps = {"bench", "plot"} if args.diagonal else {"bench", "heatmap"}

    print("=" * 60)
    print("  SEQUENCE ALIGNMENT BENCHMARK  (C backend)")
    print(f"  Scale  : {len(SCALE)} pts  [{SCALE[0]} .. {SCALE[-1]}]")
    if args.diagonal:
        print( "  Mode   : diagonal  (m = n only)")
        print( "  NW/H   : skip if n^2         > 10,000,000,000  (~10s)")
        print( "  SW     : skip if 2*n^3        > 200,000,000,000 (~40s)")
    else:
        print(f"  Grid   : {len(SCALE)}x{len(SCALE)} = {len(SCALE)**2} cells / algo")
        print( "  NW/H   : skip if m*n       > 1,000,000,000")
        print( "  SW     : skip if m*n*(m+n) > 200,000,000,000")
        print(f"  GIF    : {GIF_FPS} fps  (36 s / rotation)")
    print(f"  Steps  : {', '.join(sorted(steps))}")
    print("=" * 60)

    if args.diagonal:
        if "bench" in steps:
            compile_c()
            run_c(diagonal=True, algos=algos)
        if "plot" in steps:
            res_diag = load_csv_diag()
            print("\nGenerating diagonal comparison plot …")
            os.makedirs(_OUTDIR, exist_ok=True)
            make_diagonal_plot(res_diag, algos=algos)
    else:
        n_algos = len(algos) if algos else len(ALGOS)
        if "bench" in steps:
            compile_c()
            run_c(diagonal=False, algos=algos)
        if "gif" in steps:
            results = load_csv()
            print(f"\nGenerating GIFs ({n_algos*2} total) …")
            make_gifs(results, algos=algos)
        if "heatmap" in steps:
            results = load_csv()
            print(f"\nGenerating heatmaps ({n_algos} total) …")
            make_heatmaps(results, algos=algos)

    print("\nAll done. Output in:", _OUTDIR)
