# analysis_tools.py
import os
import numpy as np
from pathlib import Path
from scipy.stats import linregress
import matplotlib.pyplot as plt
import re
from matplotlib.colors import ListedColormap, BoundaryNorm, Normalize
from matplotlib.cm import ScalarMappable, get_cmap
from pathlib import Path

def read_series(folder, n_frames=200):
    files = sorted([f for f in os.listdir(folder) if f.endswith(".txt")],
                   key=lambda x: int(x.split('.')[0][3:]))
    series = []
    for f in files[:n_frames]:
        try:
            data = np.loadtxt(Path(folder)/f)
            series.append(data)
        except Exception:
            pass
    return series

def track_wave_front(series, fraction, step=1):
    positions, times = [], []
    for t, y in enumerate(series):
        if len(y) == 0: continue
        idx = np.where(y >= fraction)[0]
        if len(idx) > 0:
            positions.append(idx[-1])
            times.append(t*step)
    return np.array(times), np.array(positions)

def velocity_from_front(time, front):
    if len(front) > 5:
        slope, *_ = linregress(time, front)
        return slope
    return np.nan

def load_results(base_dir, fraction_threshold=2000, n_frames=200, step=1):
    """Return dicts for deterministic and stochastic runs."""
    base_dir = Path(base_dir)
    det_dir = base_dir / "Coarse_Grained"
    stoch_dir = base_dir / "Stochastic"
    det, stoch = {}, {}

    # Deterministic
    if det_dir.exists():
        for sub in sorted(det_dir.glob("param_*")):
            param_val = sub.name.split("_")[-1]
            data_folder = next(sub.glob("OutputValuesPopulation*"), None)
            if data_folder:
                series = read_series(data_folder, n_frames)
                t, f = track_wave_front(series, fraction_threshold, step)
                det[param_val] = {"t": t, "f": f, "v": velocity_from_front(t, f)}

    # Stochastic
    # if stoch_dir.exists():
    #     for param_folder in sorted(stoch_dir.glob("param_*")):
    #         param_val = param_folder.name.split("_")[-1]
    #         runs = []
    #         for sim in sorted(param_folder.glob("sim_*")):
    #             data_folder = next(sim.glob("OutputValuesPopulation*"), None)
    #             if data_folder:
    #                 series = read_series(data_folder, n_frames)
    #                 t, f = track_wave_front(series, fraction_threshold, step)
    #                 runs.append(np.interp(np.arange(len(f)), np.arange(len(f)), f))
    #         if runs:
    #             mean_front = np.mean(runs, axis=0)
    #             t = np.arange(len(mean_front))
    #             stoch[param_val] = {"t": t, "f": mean_front,
    #                                 "v": velocity_from_front(t, mean_front)}
    # ======================
# STOCHASTIC (mean field first, then velocity)
# ======================
    if stoch_dir.exists():
        for param_folder in sorted(stoch_dir.glob("param_*")):
            param_val = param_folder.name.split("_")[-1]
            print(f"Processing stochastic param {param_val}...")
            
            # --- Collect all OutputValuesPopulation folders ---
            all_runs = [next(sim.glob("OutputValuesPopulation*"), None)
                        for sim in sorted(param_folder.glob("sim_*"))]
            all_runs = [f for f in all_runs if f is not None]

            if not all_runs:
                continue

            # --- Read all runs frame-by-frame ---
            # First, determine how many frames exist in the shortest run
            n_frames = min(len(os.listdir(f)) for f in all_runs)
            all_data = []

            for run_folder in all_runs:
                run_series = []
                files = sorted([f for f in os.listdir(run_folder) if f.endswith(".txt")],
                            key=lambda x: int(x.split('.')[0][3:]))[:n_frames]
                for file in files:
                    arr = np.loadtxt(os.path.join(run_folder, file))
                    run_series.append(arr)
                all_data.append(np.array(run_series))

            # --- Compute mean field over all stochastic runs ---
            all_data = np.array(all_data)             # shape: (n_runs, n_frames, n_points)
            mean_data = np.nanmean(all_data, axis=0)  # mean over runs → shape: (n_frames, n_points)

            # --- Save mean profile to a new folder ---
            mean_folder = param_folder / "MeanOutputValuesPopulation"
            mean_folder.mkdir(exist_ok=True)
            for i, arr in enumerate(mean_data):
                np.savetxt(mean_folder / f"out{i:03d}.txt", arr)

            # --- Compute wave front and velocity from mean profile ---
            times, fronts = [], []
            for t, y in enumerate(mean_data):
                idx = np.where(y >= fraction_threshold)[0]
                if len(idx) > 0:
                    fronts.append(idx[-1])
                    times.append(t * step)
            times, fronts = np.array(times), np.array(fronts)
            v = velocity_from_front(times, fronts)

            stoch[param_val] = {"t": times, "f": fronts, "v": v}

    return det, stoch
import matplotlib.pyplot as plt

# def plot_deterministic_vs_stochastic(base_dir, step=20):
#     """
#     For each parameter value, create a 2×2 figure comparing:
#     deterministic vs stochastic (population and damaged),
#     using dynamic colormaps that adapt to number of curves.
#     """
#     base_dir = Path(base_dir)
#     det_dir = base_dir / "Coarse_Grained"
#     stoch_dir = base_dir / "Stochastic"
#     out_dir = base_dir / "Plots"
#     out_dir.mkdir(exist_ok=True)

#     param_values = sorted(
#         set([p.name.split("_")[-1] for p in det_dir.glob("param_*")]) |
#         set([p.name.split("_")[-1] for p in stoch_dir.glob("param_*")])
#     )

#     for pval in param_values:
#         print(f"Creating 2×2 comparison for parameter {pval}...")
#         fig, axs = plt.subplots(2, 2, figsize=(10, 9))
#         fig.suptitle(f"Parameter = {pval}", fontsize=14, fontweight='bold')

#         # Helper function
#         def plot_series(ax, folder, label, cmap_name="plasma"):
#             if folder is None or not folder.exists():
#                 ax.set_title(f"{label}\n(no data)", fontweight='bold')
#                 return
            
#             files = sorted([f for f in os.listdir(folder) if f.endswith(".txt")],
#                            key=lambda x: int(x.split('.')[0][3:]))
#             indices = list(range(5, len(files), step))
#             if not indices:
#                 indices = [i for i in range(len(files))]  # fallback if step too large

#             n_curves = len(indices)
#             cmap = get_cmap(cmap_name, n_curves)
#             colors = [cmap(i) for i in range(n_curves)]

#             for idx, i in enumerate(indices):
#                 y = np.loadtxt(Path(folder) / files[i])
#                 ax.plot(y, color=colors[idx], lw=2.5)

#             ax.set_title(label, fontweight='bold')
#             ax.spines['top'].set_visible(False)
#             ax.spines['right'].set_visible(False)
#             ax.set_xlabel("Spatial grid")
#             ax.set_ylabel("Density")

#             # Colorbar automatic scaling
#             norm = BoundaryNorm(np.arange(n_curves+1), cmap.N)
#             sm = ScalarMappable(cmap=cmap, norm=norm)
#             sm.set_array([])
#             cbar = plt.colorbar(sm, ax=ax, ticks=np.arange(n_curves)+0.5)
#             cbar.set_ticklabels([f"T{i}" for i in indices])
#             cbar.set_label("Time steps")

#         # Find folders
#         det_p = next(det_dir.glob(f"param_*_{pval}"), None)
#         stoch_p = next(stoch_dir.glob(f"param_*_{pval}"), None)
#         if det_p is None or stoch_p is None:
#             plt.close(fig)
#             continue

#         det_pop = next(det_p.glob("OutputValuesPopulation*"), None)
#         det_dam = next(det_p.glob("OutputValuesTumour*"), None) or next(det_p.glob("OutputValuesDamaged*"), None)

#         stoch_mean_pop = stoch_p / "MeanOutputValuesPopulation"
#         if not stoch_mean_pop.exists():
#             stoch_mean_pop = next(stoch_p.glob("sim_1/OutputValuesPopulation*"), None)
#         stoch_dam = next(stoch_p.glob("sim_1/OutputValuesTumour*"), None) or next(stoch_p.glob("sim_1/OutputValuesDamaged*"), None)

#         # Population → "plasma", Damaged → "magma"
#         plot_series(axs[0,0], det_pop, "Deterministic – Population", cmap_name="plasma")
#         plot_series(axs[1,0], det_dam, "Deterministic – Damaged", cmap_name="magma")
#         plot_series(axs[0,1], stoch_mean_pop, "Stochastic (mean) – Population", cmap_name="plasma")
#         plot_series(axs[1,1], stoch_dam, "Stochastic (mean) – Damaged", cmap_name="magma")

#         plt.tight_layout(rect=[0,0,1,0.95])
#         out_path = out_dir / f"comparison_parameter_{pval}.png"
#         plt.savefig(out_path, dpi=300)
#         plt.close(fig)

#     print(f"Comparison plots with dynamic colormaps saved in {out_dir}")
import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.cm import get_cmap
from pathlib import Path


def track_wave_front_fraction(folder, fraction):
    """
    Detect wave front position for each time step.
    Automatically detects how many .txt files exist in the folder.
    Returns (time, front_position).
    """
    if folder is None or not Path(folder).exists():
        return None, None

    files = sorted(
        [f for f in os.listdir(folder) if f.endswith(".txt")],
        key=lambda x: int(x.split('.')[0][3:])  # expects names like Out0.txt, Out1.txt, etc.
    )
    if not files:
        return None, None

    positions, times = [], []
    for t, filename in enumerate(files):
        y = np.loadtxt(Path(folder) / filename)
        if len(y) == 0:
            continue
        indices = np.where(y >= fraction)[0]
        if len(indices) == 0:
            continue
        front_index = indices[-1]
        positions.append(front_index)
        times.append(t)
    return np.array(times), np.array(positions)


def plot_fronts_comparison_deterministic_vs_stochastic(base_dir, fraction_threshold=2000, cmap_name="viridis"):
    """
    Compare travelling fronts between deterministic and stochastic models.
    - Automatically detects how many files each simulation produced.
    - Deterministic: solid line
    - Stochastic: dashed line
    - Each parameter: unique color
    """
    base_dir = Path(base_dir)
    det_dir = base_dir / "Coarse_Grained"
    stoch_dir = base_dir / "Stochastic"
    out_dir = base_dir / "Plots"
    out_dir.mkdir(exist_ok=True)

    # Detect all parameter values present
    params = sorted(
        set([p.name.split("_")[-1] for p in det_dir.glob("param_*")]) |
        set([p.name.split("_")[-1] for p in stoch_dir.glob("param_*")])
    )

    cmap = get_cmap(cmap_name, len(params))
    fig, ax = plt.subplots(figsize=(8, 5))

    for i, pval in enumerate(params):
        color = cmap(i / max(1, len(params) - 1))

        # locate folders
        det_folder = next(det_dir.glob(f"param_*_{pval}/OutputValuesPopulation*"), None)
        stoch_folder = next(stoch_dir.glob(f"param_*_{pval}/MeanOutputValuesPopulation*"), None)
        if stoch_folder is None:
            stoch_folder = next(stoch_dir.glob(f"param_*_{pval}/sim_1/OutputValuesPopulation*"), None)

        # compute fronts
        det_t, det_front = track_wave_front_fraction(det_folder, fraction_threshold)
        stoch_t, stoch_front = track_wave_front_fraction(stoch_folder, fraction_threshold)

        if det_t is not None and len(det_t) > 0:
            ax.plot(det_t, det_front, color=color, lw=2.2, label=f"{pval} (deterministic)")
        if stoch_t is not None and len(stoch_t) > 0:
            ax.plot(stoch_t, stoch_front, color=color, lw=2.0, ls="--", label=f"{pval} (stochastic)")

    # Styling
    ax.set_xlabel("Time step")
    ax.set_ylabel("Wave front position")
    ax.set_title("Travelling fronts: deterministic vs stochastic")
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.grid(alpha=0.3)

    handles, labels = ax.get_legend_handles_labels()
    ax.legend(handles, labels, frameon=False, loc="best", ncol=2)

    plt.tight_layout()
    outpath = out_dir / "fronts_deterministic_vs_stochastic.svg"
    plt.savefig(outpath, format='svg')
    plt.show()

    print(f"✅ Comparison plot saved in {out_dir}")



def plot_deterministic_vs_stochastic(base_dir, step=20):
    """
    For each parameter value, create a 2×2 figure comparing:
    deterministic vs stochastic (population and damaged),
    using dynamic colormaps that adapt to number of curves.
    Only plots existing simulations (skips missing ones).
    """
    base_dir = Path(base_dir)
    det_dir = base_dir / "Coarse_Grained"
    stoch_dir = base_dir / "Stochastic"
    out_dir = base_dir / "Plots"
    out_dir.mkdir(exist_ok=True)

    # collect parameter values from both folders
    param_values = sorted(
        set([p.name.split("_")[-1] for p in det_dir.glob("param_*")]) |
        set([p.name.split("_")[-1] for p in stoch_dir.glob("param_*")])
    )

    for pval in param_values:
        print(f"Creating 2×2 comparison for parameter {pval}...")
        fig, axs = plt.subplots(2, 2, figsize=(10, 9))
        fig.suptitle(f"Parameter = {pval}", fontsize=14, fontweight='bold')

        # Helper function to plot one panel
        def plot_series(ax, folder, label, cmap_name="plasma"):
            if folder is None or not folder.exists():
                ax.set_title(f"{label}\n(no data)", fontweight='bold', color="gray")
                ax.axis("off")
                return

            files = sorted([f for f in os.listdir(folder) if f.endswith(".txt")],
                           key=lambda x: int(x.split('.')[0][3:]))
            if len(files) == 0:
                ax.set_title(f"{label}\n(no data)", fontweight='bold', color="gray")
                ax.axis("off")
                return

            indices = list(range(5, len(files), step))
            if not indices:
                indices = [i for i in range(len(files))]  # fallback if step too large

            n_curves = len(indices)
            cmap = get_cmap(cmap_name, n_curves)
            colors = [cmap(i) for i in range(n_curves)]

            for idx, i in enumerate(indices):
                y = np.loadtxt(Path(folder) / files[i])
                ax.plot(y, color=colors[idx], lw=2.5)

            ax.set_title(label, fontweight='bold')
            ax.spines['top'].set_visible(False)
            ax.spines['right'].set_visible(False)
            ax.set_xlabel("Spatial grid")
            ax.set_ylabel("Density")

            # colorbar
            norm = BoundaryNorm(np.arange(n_curves+1), cmap.N)
            sm = ScalarMappable(cmap=cmap, norm=norm)
            sm.set_array([])
            cbar = plt.colorbar(sm, ax=ax, ticks=np.arange(n_curves)+0.5)
            cbar.set_ticklabels([f"T{i}" for i in indices])
            cbar.set_label("Time steps")

        # try to locate deterministic and stochastic folders
        det_p = next(det_dir.glob(f"param_*_{pval}"), None)
        stoch_p = next(stoch_dir.glob(f"param_*_{pval}"), None)

        # deterministic
        det_pop = det_dam = None
        if det_p and det_p.exists():
            det_pop = next(det_p.glob("OutputValuesPopulation*"), None)
            det_dam = next(det_p.glob("OutputValuesTumour*"), None) or next(det_p.glob("OutputValuesDamaged*"), None)

        # stochastic
        stoch_mean_pop = stoch_dam = None
        if stoch_p and stoch_p.exists():
            stoch_mean_pop = stoch_p / "MeanOutputValuesPopulation"
            if not stoch_mean_pop.exists():
                stoch_mean_pop = next(stoch_p.glob("sim_1/OutputValuesPopulation*"), None)
            stoch_dam = next(stoch_p.glob("sim_1/OutputValuesTumour*"), None) or next(stoch_p.glob("sim_1/OutputValuesDamaged*"), None)

        # ---- PLOTS ----
        plot_series(axs[0,0], det_pop, "Deterministic – Population", cmap_name="plasma")
        plot_series(axs[1,0], det_dam, "Deterministic – Damaged", cmap_name="magma")
        plot_series(axs[0,1], stoch_mean_pop, "Stochastic (mean) – Population", cmap_name="plasma")
        plot_series(axs[1,1], stoch_dam, "Stochastic (mean) – Damaged", cmap_name="magma")

        # remove empty panels completely if both det and stoch missing
        all_missing = all(
            folder is None or not folder.exists()
            for folder in [det_pop, det_dam, stoch_mean_pop, stoch_dam]
        )
        if all_missing:
            plt.close(fig)
            print(f"⚠️  No data found for parameter {pval}, skipping plot.")
            continue

        plt.tight_layout(rect=[0,0,1,0.95])
        out_path = out_dir / f"comparison_parameter_{pval}.svg"
        plt.savefig(out_path, format='svg')
        
        plt.close(fig)

    print(f"✅ Comparison plots (only existing data) saved in {out_dir}")

def plot_fronts_colormap(base_dir, results, title, cmap_name="viridis"):
    """
    Plot travelling fronts for multiple parameter values using a continuous colormap.
    """
    base_dir = Path(base_dir) 
    out_dir = base_dir / "Plots"
    out_dir.mkdir(exist_ok=True)
    params = sorted(results.keys(), key=lambda x: float(x))
    cmap = get_cmap(cmap_name, len(params))
    norm = Normalize(vmin=min(map(float, params)), vmax=max(map(float, params)))

    fig, ax = plt.subplots(figsize=(8,5))
    lines = []
    labels = []
    for i, param in enumerate(params):
        color = cmap(i / max(1, len(params)-1))
        res = results[param]
        # ax.plot(res["t"], res["f"], color=color, lw=2.2, label=str(param))
        line, = ax.plot(res["t"], res["f"], color=color, lw=2.2)
        lines.append(line)
        labels.append(f"{param}")

    # # colorbar: specify the axes explicitly
    # sm = ScalarMappable(cmap=cmap, norm=norm)
    # sm.set_array([])
    # cbar = fig.colorbar(sm, ax=ax)
    # cbar.set_label("Parameter value")
    ax.legend(lines, labels, title="Parameter", frameon=False, loc="best")


    ax.set_xlabel("Time step")
    ax.set_ylabel("Front position")
    ax.set_title(title)
    ax.grid(alpha=0.3)
    plt.tight_layout()
    safe_title = re.sub(r'[^a-zA-Z0-9_-]', '_', title)
    plt.savefig(out_dir / f"{safe_title}.svg", format='svg')
    plt.show()
def plot_fronts(base_dir, results, title, color):
    base_dir = Path(base_dir) 
    out_dir = base_dir / "Plots"
    out_dir.mkdir(exist_ok=True)
    
    plt.figure(figsize=(8, 5))
    for param, r in results.items():
        plt.plot(r["t"], r["f"], lw=1.8, label=f"{param}", color=color)
    
    plt.xlabel("Time step")
    plt.ylabel("Front position")
    plt.title(title)
    plt.legend(title="Parameter value")
    plt.grid(alpha=0.3)
    plt.tight_layout()
    
    # make title safe for filenames
    safe_title = re.sub(r'[^a-zA-Z0-9_-]', '_', title)
    
    plt.savefig(out_dir / f"{safe_title}.svg", format='svg')
    plt.show()

def plot_velocity_comparison(det, stoch, outpath=None):
    common = sorted(set(det.keys()) & set(stoch.keys()))
    if not common: return
    x = [float(p) for p in common]
    det_v = [det[p]["v"] for p in common]
    stoch_v = [stoch[p]["v"] for p in common]
    plt.figure(figsize=(7,5))
    plt.plot(x, det_v, '-o', label="Deterministic", color="#3A8A82")
    plt.plot(x, stoch_v, '-s', label="Stochastic", color="#A41F84")
    plt.xlabel("Parameter value")
    plt.ylabel("Velocity")
    plt.title("Stochastic/Coarse-Grained Travelling Wave Velocity comparison")
    plt.legend()
    plt.grid(alpha=0.3)
    plt.tight_layout()
    if outpath:
        plt.savefig(outpath, dpi=300)
    plt.show()
