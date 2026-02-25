import os, re
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from scipy.stats import linregress
from matplotlib.colors import BoundaryNorm, Normalize
from matplotlib.cm import ScalarMappable, get_cmap
import seaborn as sns

# ============================================================
# --- READERS ------------------------------------------------
# ============================================================

def read_series(folder, n_frames=None):
    """Read all numeric .txt profiles in a folder, sorted by frame index."""
    files = sorted([f for f in os.listdir(folder) if f.endswith(".txt")],
                   key=lambda x: int(re.findall(r'\d+', x)[0]))
    if n_frames:
        files = files[:n_frames]
    series = []
    for f in files:
        try:
            data = np.loadtxt(Path(folder) / f)
            series.append(data)
        except Exception:
            pass
    return series


def track_wave_front_fraction(folder, fraction):
    """Compute the front position (last index where value ≥ fraction) for each time step."""
    if folder is None or not Path(folder).exists():
        return None, None
    files = sorted([f for f in os.listdir(folder) if f.endswith(".txt")],
                   key=lambda x: int(re.findall(r'\d+', x)[0]))
    if not files:
        return None, None

    positions, times = [], []
    for t, filename in enumerate(files):
        y = np.loadtxt(Path(folder) / filename)
        if len(y) == 0:
            continue
        idx = np.where(y >= fraction)[0]
        if len(idx) > 0:
            positions.append(idx[-1])
            times.append(t)
    return np.array(times), np.array(positions)


def velocity_from_front(time, front):
    """Estimate wave velocity as linear regression slope of front position."""
    if len(front) > 5:
        slope, *_ = linregress(time, front)
        return slope
    return np.nan


# ============================================================
# --- LOAD RESULTS (NEW FOLDER NAMES) ------------------------
# ============================================================

def load_results(base_dir, fraction_threshold=400, step=1):
    """
    Read simulation outputs for folders named like:
    'survival_rate_X_therapy_interval_Y'
    """
    base_dir = Path(base_dir)
    det_dir = base_dir / "Coarse_Grained"
    stoch_dir = base_dir / "Stochastic"
    det, stoch = {}, {}

    # Deterministic runs
    if det_dir.exists():
        for sub in sorted(det_dir.glob("survival_rate_*_therapy_interval_*")):
            param_val = sub.name.replace("survival_rate_", "").replace("_therapy_interval_", ", interval=")
            data_folder = next(sub.glob("OutputValuesPopulation*"), None)
            if data_folder:
                t, f = track_wave_front_fraction(data_folder, fraction_threshold)
                det[param_val] = {"t": t, "f": f, "v": velocity_from_front(t, f)}

    # Stochastic runs (mean field)
    if stoch_dir.exists():
        for param_folder in sorted(stoch_dir.glob("survival_rate_*_therapy_interval_*")):
            param_val = param_folder.name.replace("survival_rate_", "").replace("_therapy_interval_", ", interval=")
            runs = [next(sim.glob("OutputValuesPopulation*"), None)
                    for sim in sorted(param_folder.glob("sim_*"))]
            runs = [f for f in runs if f is not None]
            if not runs:
                continue

            n_frames = min(len(os.listdir(f)) for f in runs)
            all_data = []
            for run_folder in runs:
                files = sorted([f for f in os.listdir(run_folder) if f.endswith(".txt")],
                               key=lambda x: int(re.findall(r'\d+', x)[0]))[:n_frames]
                run_series = [np.loadtxt(Path(run_folder) / file) for file in files]
                all_data.append(np.array(run_series))

            all_data = np.array(all_data)
            mean_data = np.nanmean(all_data, axis=0)

            mean_folder = param_folder / "MeanOutputValuesPopulation"
            mean_folder.mkdir(exist_ok=True)
            for i, arr in enumerate(mean_data):
                np.savetxt(mean_folder / f"out{i:03d}.txt", arr)

            times, fronts = [], []
            for t, y in enumerate(mean_data):
                idx = np.where(y >= fraction_threshold)[0]
                if len(idx) > 0:
                    fronts.append(idx[-1])
                    times.append(t)
            times, fronts = np.array(times), np.array(fronts)
            stoch[param_val] = {"t": times, "f": fronts, "v": velocity_from_front(times, fronts)}

    return det, stoch


# ============================================================
# --- PLOTS ---------------------------------------------------
# ============================================================

def plot_fronts_colormap(base_dir, results, title, cmap_name="viridis"):
    base_dir = Path(base_dir)
    out_dir = base_dir / "Plots"
    out_dir.mkdir(exist_ok=True)

    params = sorted(results.keys())
    cmap = get_cmap(cmap_name, len(params))

    fig, ax = plt.subplots(figsize=(8, 5))
    lines, labels = [], []
    for i, param in enumerate(params):
        color = cmap(i / max(1, len(params)-1))
        res = results[param]
        line, = ax.plot(res["t"], res["f"], color=color, lw=2.2)
        lines.append(line)
        labels.append(param)
    ax.legend(lines, labels, title="(survival, interval)", frameon=False, loc="best")
    ax.set_xlabel("Time step")
    ax.set_ylabel("Front position")
    ax.set_title(title)
    ax.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(out_dir / f"{title.replace(' ', '_')}.svg", format='svg')
    plt.show()


def plot_fronts_comparison_deterministic_vs_stochastic(base_dir, fraction_threshold=2000, cmap_name="viridis"):
    """Compare deterministic vs stochastic fronts for each parameter combination."""
    base_dir = Path(base_dir)
    det_dir = base_dir / "Coarse_Grained"
    stoch_dir = base_dir / "Stochastic"
    out_dir = base_dir / "Plots"
    out_dir.mkdir(exist_ok=True)

    params = sorted(
        set([p.name for p in det_dir.glob("survival_rate_*_therapy_interval_*")]) |
        set([p.name for p in stoch_dir.glob("survival_rate_*_therapy_interval_*")])
    )
    cmap = get_cmap(cmap_name, len(params))
    fig, ax = plt.subplots(figsize=(8, 5))

    for i, pname in enumerate(params):
        color = cmap(i / max(1, len(params)-1))
        det_folder = next(det_dir.glob(f"{pname}/OutputValuesPopulation*"), None)
        stoch_folder = next(stoch_dir.glob(f"{pname}/MeanOutputValuesPopulation*"), None)
        if stoch_folder is None:
            stoch_folder = next(stoch_dir.glob(f"{pname}/sim_1/OutputValuesPopulation*"), None)

        det_t, det_f = track_wave_front_fraction(det_folder, fraction_threshold)
        stoch_t, stoch_f = track_wave_front_fraction(stoch_folder, fraction_threshold)

        label_base = pname.replace("survival_rate_", "Fs=").replace("_therapy_interval_", ", Int=")
        if det_t is not None and len(det_t) > 0:
            ax.plot(det_t, det_f, color=color, lw=2.2, label=f"{label_base} (det)")
        if stoch_t is not None and len(stoch_t) > 0:
            ax.plot(stoch_t, stoch_f, color=color, lw=2.0, ls="--", label=f"{label_base} (stoch)")

    ax.set_xlabel("Time step")
    ax.set_ylabel("Front position")
    ax.set_title("Travelling fronts: deterministic vs stochastic")
    ax.legend(frameon=False, loc="best", ncol=2)
    plt.tight_layout()
    plt.savefig(out_dir / "fronts_deterministic_vs_stochastic.svg", format='svg')
    plt.show()

def plot_velocity_heatmap(base_dir, det, stoch, model="deterministic", cmap_name="viridis"):
    """
    Create a 2D heatmap of wave velocities as a function of:
    - survival_rate (x-axis)
    - therapy_interval (y-axis)
    model: "deterministic" or "stochastic"
    """
    base_dir = Path(base_dir)
    out_dir = base_dir / "Plots"
    out_dir.mkdir(exist_ok=True)

    data = det if model == "deterministic" else stoch
    if not data:
        print(f"⚠️ No {model} data available for velocity map.")
        return

    # Extract numerical values
    entries = []
    for key, res in data.items():
        match = re.findall(r"([0-9]*\.?[0-9]+)", key)
        if len(match) >= 2:
            survival = float(match[0])
            interval = float(match[1])
            v = res["v"] if not np.isnan(res["v"]) else 0
            entries.append((survival, interval, v))

    if not entries:
        print("⚠️ Could not extract parameter values from folder names.")
        return

    # Convert to structured grid
    surv_vals = sorted(set(e[0] for e in entries))
    int_vals = sorted(set(e[1] for e in entries))
    V = np.zeros((len(int_vals), len(surv_vals)))

    for s, i, v in entries:
        y_idx = int_vals.index(i)
        x_idx = surv_vals.index(s)
        V[y_idx, x_idx] = v
    print(v)
    # Plot heatmap
    cmap_name = sns.color_palette("ch:s=-.2,r=.1", as_cmap=True)

    fig, ax = plt.subplots(figsize=(7, 5))
    im = ax.imshow(V, cmap=cmap_name, origin="lower",
                   extent=[min(surv_vals), max(surv_vals),
                           min(int_vals), max(int_vals)],
                   aspect="auto")

    cbar = plt.colorbar(im, ax=ax)
    cbar.set_label("Wave velocity")

    ax.set_xlabel("Survival rate (Fs)")
    ax.set_ylabel("Therapy interval (days)")
    ax.set_title(f"Velocity heatmap ({model})")
    ax.grid(False)

    plt.tight_layout()
    plt.savefig(out_dir / f"velocity_heatmap_{model}.svg", format='svg')
    plt.savefig(out_dir / f"velocity_heatmap_{model}.png", dpi=300)
    plt.show()
    print(f"✅ Velocity heatmap ({model}) saved in {out_dir}")

# def plot_wavefront_parametric_comparisons(det, stoch, base_dir, cmap_name="viridis"):
#     import matplotlib.pyplot as plt
#     from matplotlib.cm import get_cmap
#     from pathlib import Path
#     import re

#     base_dir = Path(base_dir)
#     out_dir = base_dir / "Plots"
#     out_dir.mkdir(parents=True, exist_ok=True)
#     print(f"Saving plots in: {out_dir.resolve()}")

#     if not det and not stoch:
#         print("⚠️ No data to plot.")
#         return

#     # --- Extract survival_rate (Fs) and interval from string keys like "0.3, interval=14" ---
#     def parse_key(key):
#         m = re.match(r"([\d\.]+),\s*interval=(\d+)", key)
#         return (float(m.group(1)), float(m.group(2))) if m else (None, None)

#     param_map = {k: parse_key(k) for k in det.keys() | stoch.keys()}
#     fs_values = sorted(set(v[0] for v in param_map.values() if v[0] is not None))
#     intervals = sorted(set(v[1] for v in param_map.values() if v[1] is not None))
#     print(fs_values)
#     print(det)
#     # --- 1️⃣ For each fixed Fs ---
#     for fs in fs_values:
#         plt.figure(figsize=(7,5))
#         cmap = get_cmap(cmap_name, len(intervals))
#         for i, interv in enumerate(intervals):
#             key = f"{fs}, interval={interv}"
#             print(key)
#             color = cmap(i / max(1, len(intervals)-1))
#             if key in det:
#                 plt.plot(det[key]["t"], det[key]["f"], color=color, lw=2.2, label=f"Int={interv} (Det.)")
#             if key in stoch:
#                 plt.plot(stoch[key]["t"], stoch[key]["f"], color=color, lw=1.8, ls="--", label=f"Int={interv} (Stoch.)")
#         plt.xlabel("Time step")
#         plt.ylabel("Wavefront position")
#         plt.title(f"Wavefront evolution (Fs = {fs})")
#         plt.grid(alpha=0.3)
#         plt.legend(frameon=False, ncol=2)
#         plt.tight_layout()
#         outfile = out_dir / f"wavefront_Fs_{fs}.svg"
#         plt.savefig(outfile, format="svg")
#         print(f"✅ Saved {outfile}")
#         plt.close()

#     # --- 2️⃣ For each fixed interval ---
#     for interv in intervals:
#         plt.figure(figsize=(7,5))
#         cmap = get_cmap(cmap_name, len(fs_values))
#         for i, fs in enumerate(fs_values):
#             key = f"{fs}, interval={interv}"
#             color = cmap(i / max(1, len(fs_values)-1))
#             if key in det:
#                 plt.plot(det[key]["t"], det[key]["f"], color=color, lw=2.2, label=f"Fs={fs} (Det.)")
#             if key in stoch:
#                 plt.plot(stoch[key]["t"], stoch[key]["f"], color=color, lw=1.8, ls="--", label=f"Fs={fs} (Stoch.)")
#         plt.xlabel("Time step")
#         plt.ylabel("Wavefront position")
#         plt.title(f"Wavefront evolution (Therapy interval = {interv})")
#         plt.grid(alpha=0.3)
#         plt.legend(frameon=False, ncol=2)
#         plt.tight_layout()
#         outfile = out_dir / f"wavefront_interval_{interv}.svg"
#         plt.savefig(outfile, format="svg")
#         print(f"✅ Saved {outfile}")
#         plt.close()

#     print(f"✅ Wavefront comparison plots saved in {out_dir}")

# def plot_fronts_colormap2(base_dir, results, title="wavefronts", cmap_name="viridis"):
#     """
#     Plot travelling fronts grouped by survival fraction (Fs) and therapy interval.
#     - results: dict with keys like '0.3, interval=14'
#     - Creates separate plots:
#         1. All Fs fixed, varying interval.
#         2. All interval fixed, varying Fs.
#     """
#     import re
#     import matplotlib.pyplot as plt
#     from matplotlib.cm import get_cmap
#     from pathlib import Path

#     base_dir = Path(base_dir)
#     out_dir = base_dir / "Plots"
#     out_dir.mkdir(parents=True, exist_ok=True)

#     if not results:
#         print("⚠️ No results provided to plot.")
#         return

#     # --- Extract parameter values from keys like "0.3, interval=14"
#     def parse_key(key):
#         m = re.match(r"([\d\.]+),\s*interval=(\d+)", key)
#         return (float(m.group(1)), float(m.group(2))) if m else (None, None)

#     parsed = {k: parse_key(k) for k in results.keys()}
#     fs_values = sorted(set(v[0] for v in parsed.values() if v[0] is not None))
#     intervals = sorted(set(v[1] for v in parsed.values() if v[1] is not None))

#     print(f"Detected survival fractions: {fs_values}")
#     print(f"Detected therapy intervals: {intervals}")

#     # === 1️⃣ PLOT for each FIXED Fs (varying interval)
#     for fs in fs_values:
#         subset = {k: v for k, v in parsed.items() if v[0] == fs}
#         if not subset:
#             continue

#         cmap = get_cmap(cmap_name, len(subset))
#         fig, ax = plt.subplots(figsize=(8, 5))
#         lines, labels = [], []
#         for i, (key, (fs_val, interval)) in enumerate(sorted(subset.items(), key=lambda x: x[1][1])):
#             color = cmap(i / max(1, len(subset)-1))
#             res = results[key]
#             line, = ax.plot(res["t"], res["f"], color=color, lw=2.2)
#             lines.append(line)
#             labels.append(f"interval={interval}")
#         ax.legend(lines, labels, title=f"Fs = {fs}", frameon=False)
#         ax.set_xlabel("Time step")
#         ax.set_ylabel("Front position")
#         ax.set_title(f"Wavefronts (Fs={fs}, varying intervals)")
#         ax.grid(alpha=0.3)
#         plt.tight_layout()
#         fname = out_dir / f"wavefronts_Fs_{fs}.svg"
#         plt.savefig(fname, format="svg")
#         plt.close(fig)
#         print(f"✅ Saved {fname}")

#     # === 2️⃣ PLOT for each FIXED interval (varying Fs)
#     for interval in intervals:
#         subset = {k: v for k, v in parsed.items() if v[1] == interval}
#         if not subset:
#             continue

#         cmap = get_cmap(cmap_name, len(subset))
#         fig, ax = plt.subplots(figsize=(8, 5))
#         lines, labels = [], []
#         for i, (key, (fs_val, interv)) in enumerate(sorted(subset.items(), key=lambda x: x[1][0])):
#             color = cmap(i / max(1, len(subset)-1))
#             res = results[key]
#             line, = ax.plot(res["t"], res["f"], color=color, lw=2.2)
#             lines.append(line)
#             labels.append(f"Fs={fs_val}")
#         ax.legend(lines, labels, title=f"Interval = {interval}", frameon=False)
#         ax.set_xlabel("Time step")
#         ax.set_ylabel("Front position")
#         ax.set_title(f"Wavefronts (interval={interval}, varying Fs)")
#         ax.grid(alpha=0.3)
#         plt.tight_layout()
#         fname = out_dir / f"wavefronts_interval_{interval}.svg"
#         plt.savefig(fname, format="svg")
#         plt.close(fig)
#         print(f"✅ Saved {fname}")

#     # === 3️⃣ Optional: global overview plot
#     fig, ax = plt.subplots(figsize=(8,5))
#     cmap = get_cmap(cmap_name, len(results))
#     for i, (key, res) in enumerate(results.items()):
#         color = cmap(i / max(1, len(results)-1))
#         ax.plot(res["t"], res["f"], color=color, lw=1.8, label=key)
#     ax.legend(frameon=False, fontsize=8)
#     ax.set_xlabel("Time step")
#     ax.set_ylabel("Front position")
#     ax.set_title("All wavefronts (overview)")
#     ax.grid(alpha=0.3)
#     plt.tight_layout()
#     fname = out_dir / "wavefronts_all.svg"
#     plt.savefig(fname, format="svg")
#     plt.close(fig)
#     print(f"✅ Saved global overview plot: {fname}")
def plot_fronts_colormap2(base_dir, results, title="wavefronts"):
    import re
    import matplotlib.pyplot as plt
    import seaborn as sns
    from pathlib import Path

    # --- Seaborn style (ONCE)
    sns.set_theme(style="whitegrid", context="talk")

    # --- Seaborn colormap
    cmap_int = sns.color_palette("ch:s=-.3,r=.3", as_cmap=True)
    cmap_fs =  sns.color_palette("ch:s=-.8,r=.1", as_cmap=True)
    base_dir = Path(base_dir)
    out_dir = base_dir / "Plots"
    out_dir.mkdir(parents=True, exist_ok=True)

    if not results:
        print("⚠️ No results provided to plot.")
        return

    # --- Extract parameters
    def parse_key(key):
        m = re.match(r"([\d\.]+),\s*interval=(\d+)", key)
        return (float(m.group(1)), float(m.group(2))) if m else (None, None)

    parsed = {k: parse_key(k) for k in results.keys()}
    fs_values = sorted(set(v[0] for v in parsed.values() if v[0] is not None))
    intervals = sorted(set(v[1] for v in parsed.values() if v[1] is not None))

    print(f"Detected survival fractions: {fs_values}")
    print(f"Detected therapy intervals: {intervals}")

    # === 1️⃣ Fixed Fs, varying interval
    for fs in fs_values:
        subset = {k: v for k, v in parsed.items() if v[0] == fs}
        if not subset:
            continue

        fig, ax = plt.subplots(figsize=(8, 5))

        for i, (key, (_, interval)) in enumerate(
            sorted(subset.items(), key=lambda x: x[1][1])
        ):
            color = cmap_fs(i / max(1, len(subset) - 1))
            res = results[key]
            ax.plot(res["t"], res["f"], color=color, lw=2.2, label=f"interval={interval}")

        ax.legend(title=f"Fs = {fs}", frameon=False)
        ax.set_xlabel("Time step")
        ax.set_ylabel("Front position")
        ax.set_title(f"Wavefronts (Fs={fs}, varying intervals)")
        ax.set_xlim([0, 100])
        ax.set_ylim([0, 50])
        plt.tight_layout()

        fname = out_dir / f"wavefronts_Fs_{fs}.svg"
        plt.savefig(fname)
        plt.close(fig)
        print(f"✅ Saved {fname}")

    # === 2️⃣ Fixed interval, varying Fs
    for interval in intervals:
        subset = {k: v for k, v in parsed.items() if v[1] == interval}
        if not subset:
            continue

        fig, ax = plt.subplots(figsize=(8, 5))

        for i, (key, (fs_val, _)) in enumerate(
            sorted(subset.items(), key=lambda x: x[1][0])
        ):
            color = cmap_int(i / max(1, len(subset) - 1))
            res = results[key]
            ax.plot(res["t"], res["f"], color=color, lw=2.2, label=f"Fs={fs_val}")

        ax.legend(title=f"Interval = {interval}", frameon=False)
        ax.set_xlabel("Time step")
        ax.set_ylabel("Front position")
        ax.set_xlim([0, 100])
        ax.set_ylim([0, 50])
        ax.set_title(f"Wavefronts (interval={interval}, varying Fs)")
        plt.tight_layout()

        fname = out_dir / f"wavefronts_interval_{interval}.svg"
        plt.savefig(fname)
        plt.close(fig)
        print(f"✅ Saved {fname}")

    # === 3️⃣ Global overview
    # fig, ax = plt.subplots(figsize=(8, 5))

    # for i, (key, res) in enumerate(results.items()):
    #     color = cmap(i / max(1, len(results) - 1))
    #     ax.plot(res["t"], res["f"], color=color, lw=1.8, label=key)

    # ax.legend(frameon=False, fontsize=8)
    # ax.set_xlabel("Time step")
    # ax.set_ylabel("Front position")
    # ax.set_title("All wavefronts (overview)")
    # plt.tight_layout()

    # fname = out_dir / "wavefronts_all.svg"
    # plt.savefig(fname)
    # plt.close(fig)
    # print(f"✅ Saved global overview plot: {fname}")

def plot_deterministic_vs_stochastic_parametric(base_dir, step=20):
    """
    Extended version of plot_deterministic_vs_stochastic:
    - Generates 2×2 comparison plots (population & damaged, deterministic vs stochastic)
    - Detects parameter combinations: survival fraction (Fs) and therapy interval
    - Groups and plots simulations for fixed Fs (varying intervals) and fixed interval (varying Fs)
    """
    import re
    import os
    import matplotlib.pyplot as plt
    from matplotlib.cm import get_cmap
    from matplotlib.colors import BoundaryNorm
    from matplotlib.cm import ScalarMappable
    from pathlib import Path

    base_dir = Path(base_dir)
    det_dir = base_dir / "Coarse_Grained"
    stoch_dir = base_dir / "Stochastic"
    out_dir = base_dir / "Plots"
    out_dir.mkdir(exist_ok=True)

    # === Helper to extract (Fs, interval) from folder name ===
    def extract_params(name):
        m = re.search(r"survival_rate_([\d\.]+)_therapy_interval_([\d\.]+)", name)
        return (m.group(1), m.group(2)) if m else (None, None)

    # === Collect all parameter combinations ===
    print(list(det_dir.glob("param_*")) + list(stoch_dir.glob("param_*")))
    all_params = set()
    for d in list(det_dir.glob("param_*")) + list(stoch_dir.glob("param_*")):
        print(d)
        fs, interval = extract_params(d.name)
        print(fs)
        if fs and interval:
            all_params.add((fs, interval))
    if not all_params:
        print("⚠️ No parameterized runs found.")
        return

    fs_values = sorted({p[0] for p in all_params}, key=float)
    intervals = sorted({p[1] for p in all_params}, key=float)
    print(f"Detected survival fractions (Fs): {fs_values}")
    print(f"Detected therapy intervals: {intervals}")

    # === Base function to plot one simulation series ===
    def plot_series(ax, folder, label, cmap_name="plasma"):
        if folder is None or not folder.exists():
            ax.set_title(f"{label}\n(no data)", fontweight="bold", color="gray")
            ax.axis("off")
            return
        files = sorted([f for f in os.listdir(folder) if f.endswith(".txt")],
                       key=lambda x: int(re.findall(r'\d+', x)[0]))
        if not files:
            ax.set_title(f"{label}\n(no data)", fontweight="bold", color="gray")
            ax.axis("off")
            return

        indices = list(range(5, len(files), step))
        if not indices:
            indices = [i for i in range(len(files))]
        n_curves = len(indices)
        cmap = get_cmap(cmap_name, n_curves)
        colors = [cmap(i) for i in range(n_curves)]

        for idx, i in enumerate(indices):
            y = np.loadtxt(Path(folder) / files[i])
            ax.plot(y, color=colors[idx], lw=2.5)

        ax.set_title(label, fontweight="bold")
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        ax.set_xlabel("Spatial grid")
        ax.set_ylabel("Density")

        norm = BoundaryNorm(np.arange(n_curves+1), cmap.N)
        sm = ScalarMappable(cmap=cmap, norm=norm)
        sm.set_array([])
        cbar = plt.colorbar(sm, ax=ax, ticks=np.arange(n_curves)+0.5)
        cbar.set_ticklabels([f"T{i}" for i in indices])
        cbar.set_label("Time steps")

    # === 1️⃣ Per-parameter plots (like before) ===
    for fs, interval in all_params:
        label_tag = f"Fs={fs}_interval={interval}"
        print(f"Creating 2×2 comparison for {label_tag}...")

        fig, axs = plt.subplots(2, 2, figsize=(10, 9))
        fig.suptitle(f"Survival rate = {fs}, Therapy interval = {interval}",
                     fontsize=14, fontweight='bold')

        # find deterministic and stochastic folders
        det_p = next(det_dir.glob(f"*survival_rate_{fs}_therapy_interval_{interval}*"), None)
        stoch_p = next(stoch_dir.glob(f"*survival_rate_{fs}_therapy_interval_{interval}*"), None)

        # locate output folders
        det_pop = det_dam = None
        if det_p and det_p.exists():
            det_pop = next(det_p.glob("OutputValuesPopulation*"), None)
            det_dam = next(det_p.glob("OutputValuesDamaged*"), None) or next(det_p.glob("OutputValuesTumour*"), None)

        stoch_mean_pop = stoch_dam = None
        if stoch_p and stoch_p.exists():
            stoch_mean_pop = stoch_p / "MeanOutputValuesPopulation"
            if not stoch_mean_pop.exists():
                stoch_mean_pop = next(stoch_p.glob("sim_1/OutputValuesPopulation*"), None)
            stoch_dam = next(stoch_p.glob("sim_1/OutputValuesDamaged*"), None) or next(stoch_p.glob("sim_1/OutputValuesTumour*"), None)

        # plot all panels
        plot_series(axs[0,0], det_pop, "Deterministic – Population", cmap_name="plasma")
        plot_series(axs[1,0], det_dam, "Deterministic – Damaged", cmap_name="magma")
        plot_series(axs[0,1], stoch_mean_pop, "Stochastic (mean) – Population", cmap_name="plasma")
        plot_series(axs[1,1], stoch_dam, "Stochastic (mean) – Damaged", cmap_name="magma")

        # skip empty figures
        all_missing = all(
            folder is None or not folder.exists()
            for folder in [det_pop, det_dam, stoch_mean_pop, stoch_dam]
        )
        if all_missing:
            plt.close(fig)
            print(f"⚠️ No data for {label_tag}, skipping.")
            continue

        plt.tight_layout(rect=[0,0,1,0.95])
        out_path = out_dir / f"comparison_Fs_{fs}_interval_{interval}.svg"
        plt.savefig(out_path, format='svg')
        plt.close(fig)
        print(f"✅ Saved {out_path}")

    # === 2️⃣ Group plots: fixed Fs (varying interval) ===
    for fs in fs_values:
        plt.figure(figsize=(8,5))
        cmap = get_cmap("viridis", len(intervals))
        lines, labels = [], []
        for i, interval in enumerate(intervals):
            det_folder = next(det_dir.glob(f"*survival_rate_{fs}_therapy_interval_{interval}*/OutputValuesPopulation*"), None)
            if not det_folder: continue
            files = sorted([f for f in os.listdir(det_folder) if f.endswith(".txt")],
                           key=lambda x: int(re.findall(r'\d+', x)[0]))
            if not files: continue
            arr = np.loadtxt(Path(det_folder)/files[-1])
            color = cmap(i / max(1, len(intervals)-1))
            line, = plt.plot(arr, color=color, lw=2.2)
            lines.append(line)
            labels.append(f"interval={interval}")
        if not lines:
            plt.close()
            continue
        plt.legend(lines, labels, title=f"Fs={fs}", frameon=False)
        plt.xlabel("Spatial grid")
        plt.ylabel("Population density")
        plt.title(f"Deterministic population (Fs={fs}, varying intervals)")
        plt.tight_layout()
        plt.savefig(out_dir / f"group_Fs_{fs}.svg", format='svg')
        plt.close()
        print(f"✅ Saved group_Fs_{fs}.svg")

    # === 3️⃣ Group plots: fixed interval (varying Fs) ===
    for interval in intervals:
        plt.figure(figsize=(8,5))
        cmap = get_cmap("plasma", len(fs_values))
        lines, labels = [], []
        for i, fs in enumerate(fs_values):
            det_folder = next(det_dir.glob(f"*survival_rate_{fs}_therapy_interval_{interval}*/OutputValuesPopulation*"), None)
            if not det_folder: continue
            files = sorted([f for f in os.listdir(det_folder) if f.endswith(".txt")],
                           key=lambda x: int(re.findall(r'\d+', x)[0]))
            if not files: continue
            arr = np.loadtxt(Path(det_folder)/files[-1])
            color = cmap(i / max(1, len(fs_values)-1))
            line, = plt.plot(arr, color=color, lw=2.2)
            lines.append(line)
            labels.append(f"Fs={fs}")
        if not lines:
            plt.close()
            continue
        plt.legend(lines, labels, title=f"Interval={interval}", frameon=False)
        plt.xlabel("Spatial grid")
        plt.ylabel("Population density")
        plt.title(f"Deterministic population (interval={interval}, varying Fs)")
        plt.tight_layout()
        plt.savefig(out_dir / f"group_interval_{interval}.svg", format='svg')
        plt.close()
        print(f"✅ Saved group_interval_{interval}.svg")

    print(f"\n✅ All comparison plots saved in {out_dir}")
