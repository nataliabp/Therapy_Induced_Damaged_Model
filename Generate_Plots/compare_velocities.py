#!/usr/bin/env python3
"""
Compare deterministic and stochastic simulations across varied parameters.
Assumes folder structure created by run_model.sh:
DATA/<timestamp>/
    ├── Coarse_Grained/param_<name>_<value>/
    ├── Stochastic/param_<name>_<value>/sim_1/...
"""

import os
import sys
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import linregress
from pathlib import Path

plt.rcParams.update({
    "font.size": 13,
    "axes.labelsize": 14,
    "axes.titlesize": 15,
    "legend.fontsize": 11,
    "axes.linewidth": 1.6,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "xtick.major.width": 1.4,
    "ytick.major.width": 1.4,
    "xtick.major.size": 5,
    "ytick.major.size": 5,
})

# ======================
# CONFIGURATION
# ======================
if len(sys.argv) < 2:
    print("Usage: python compare_velocities.py <results_dir>")
    sys.exit(1)

BASE_DIR = Path(sys.argv[1])
FRACTION_THRESHOLD = 2000    # wave front threshold
STEP = 1                     # time step spacing
N_FRAMES = 150               # limit frames if needed

COLORS = {
    "det": "#3A8A82",
    "stoch": "#A41F84",
}

# ======================
# HELPER FUNCTIONS
# ======================
def read_series(folder):
    """Return sorted list of .txt files and numeric data arrays."""
    files = sorted(
        [f for f in os.listdir(folder) if f.endswith(".txt")],
        key=lambda x: int(x.split('.')[0][3:])
    )
    series = []
    for f in files[:N_FRAMES]:
        try:
            data = np.loadtxt(Path(folder) / f)
            series.append(data)
        except Exception:
            pass
    return series

def track_wave_front(series, fraction):
    """Compute front index over time for a single simulation."""
    positions, times = [], []
    for t, y in enumerate(series):
        if len(y) == 0:
            continue
        idx = np.where(y >= fraction)[0]
        if len(idx) > 0:
            positions.append(idx[-1])
            times.append(t * STEP)
    return np.array(times), np.array(positions)

def velocity_from_front(time, front):
    """Linear regression slope as velocity."""
    if len(front) > 5:
        slope, _, _, _, _ = linregress(time, front)
        return slope
    return np.nan

# ======================
# LOAD DETERM. SIMS
# ======================
det_dir = BASE_DIR / "Coarse_Grained"
det_results = {}

if det_dir.exists():
    for sub in sorted(det_dir.glob("param_*")):
        param_val = sub.name.split("_")[-1]
        data_folder = next(sub.glob("OutputValuesPopulation*"), None)
        if data_folder is None:
            continue
        series = read_series(data_folder)
        t, f = track_wave_front(series, FRACTION_THRESHOLD)
        v = velocity_from_front(t, f)
        det_results[param_val] = {"t": t, "f": f, "v": v}

# ======================
# LOAD STOCH. SIMS
# ======================
stoch_dir = BASE_DIR / "Stochastic"
stoch_results = {}

if stoch_dir.exists():
    for param_folder in sorted(stoch_dir.glob("param_*")):
        param_val = param_folder.name.split("_")[-1]
        runs = []
        for sim in sorted(param_folder.glob("sim_*")):
            data_folder = next(sim.glob("OutputValuesPopulation*"), None)
            if data_folder is None:
                continue
            series = read_series(data_folder)
            t, f = track_wave_front(series, FRACTION_THRESHOLD)
            runs.append(np.interp(np.arange(len(f)), np.arange(len(f)), f))
        # Mean over runs
        if runs:
            mean_front = np.mean(runs, axis=0)
            t = np.arange(len(mean_front))
            v = velocity_from_front(t, mean_front)
            stoch_results[param_val] = {"t": t, "f": mean_front, "v": v}

# ======================
# PLOTTING
# ======================
plots_dir = BASE_DIR / "Plots"
plots_dir.mkdir(exist_ok=True)

# ---- 1. Deterministic comparisons ----
plt.figure(figsize=(8,5))
for param, res in det_results.items():
    plt.plot(res["t"], res["f"], label=f"{param}", lw=1.8, color=COLORS["det"])
plt.xlabel("Time step")
plt.ylabel("Front position")
plt.title("Deterministic wave fronts")
plt.legend(title="Parameter value")
plt.grid(alpha=0.3)
plt.tight_layout()
plt.savefig(plots_dir / "deterministic_fronts.png", dpi=300)
plt.close()

# ---- 2. Stochastic comparisons (mean) ----
plt.figure(figsize=(8,5))
for param, res in stoch_results.items():
    plt.plot(res["t"], res["f"], label=f"{param}", lw=1.8, color=COLORS["stoch"])
plt.xlabel("Time step")
plt.ylabel("Mean front position")
plt.title("Stochastic mean wave fronts")
plt.legend(title="Parameter value")
plt.grid(alpha=0.3)
plt.tight_layout()
plt.savefig(plots_dir / "stochastic_means.png", dpi=300)
plt.close()

# ---- 3. Compare deterministic vs stochastic velocities ----
common_params = sorted(set(det_results.keys()) & set(stoch_results.keys()))
if common_params:
    det_v = [det_results[p]["v"] for p in common_params]
    stoch_v = [stoch_results[p]["v"] for p in common_params]
    x = [float(p) for p in common_params]

    plt.figure(figsize=(7,5))
    plt.plot(x, det_v, '-o', label="Deterministic", color=COLORS["det"])
    plt.plot(x, stoch_v, '-s', label="Stochastic", color=COLORS["stoch"])
    plt.xlabel("Parameter value")
    plt.ylabel("Velocity")
    plt.title("Velocity comparison")
    plt.legend()
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(plots_dir / "velocity_comparison.png", dpi=300)
    plt.close()

print(f"Plots saved in {plots_dir}")
