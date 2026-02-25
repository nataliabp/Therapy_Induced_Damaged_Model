import os
import re
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from scipy.stats import linregress
from matplotlib.colors import Normalize, BoundaryNorm
from matplotlib.cm import ScalarMappable, get_cmap


# =======================================================================================
# --- FUCNTIONS TO DO TRAVELLING WAVE VELOCITIES PLOTS AND POPULATION EVOLUTION PLOTS ---
# =======================================================================================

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
# --- DATA INGESTION -----------------------------------------
# ============================================================

def load_results(base_dir, fraction_threshold=200, step=1):
    """
    Read simulation outputs and compute front positions + velocities.
    Returns dicts for deterministic and stochastic simulations.
    """
    base_dir = Path(base_dir)
    det_dir = base_dir / "Coarse_Grained"
    stoch_dir = base_dir / "Stochastic"
    det, stoch = {}, {}

    # Deterministic runs
    if det_dir.exists():
        for sub in sorted(det_dir.glob("param_*")):
            param_val = sub.name.split("_")[-1]
            data_folder = next(sub.glob("OutputValuesPopulation*"), None)
            if data_folder:
                t, f = track_wave_front_fraction(data_folder, fraction_threshold)
                det[param_val] = {"t": t, "f": f, "v": velocity_from_front(t, f)}

    # Stochastic runs (mean field computation)
    if stoch_dir.exists():
        for param_folder in sorted(stoch_dir.glob("param_*")):
            param_val = param_folder.name.split("_")[-1]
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

            # Save mean profiles
            mean_folder = param_folder / "MeanOutputValuesPopulation"
            mean_folder.mkdir(exist_ok=True)
            for i, arr in enumerate(mean_data):
                np.savetxt(mean_folder / f"out{i:03d}.txt", arr)

            # Compute fronts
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
# --- PLOTTING ------------------------------------------------
# ============================================================

def plot_fronts_colormap(base_dir, results, title, cmap_name="viridis"):
    """Plot fronts for multiple parameters with a smooth colormap and legend."""
    base_dir = Path(base_dir)
    out_dir = base_dir / "Plots"
    out_dir.mkdir(exist_ok=True)

    params = sorted(results.keys(), key=lambda x: float(x))
    
   
    cmap = get_cmap(cmap_name, len(params))
  
    fig, ax = plt.subplots(figsize=(8, 5))
    lines, labels = [], []
    for i, param in enumerate(params):
        color = cmap(i / max(1, len(params)-1))
        res = results[param]
        line, = ax.plot(res["t"], res["f"], color=color, lw=2.2)
        lines.append(line)
        labels.append(f"{param}")
    ax.legend(lines, labels, title="Parameter", frameon=False, loc="best")
    ax.set_xlabel("Time step")
    ax.set_ylabel("Front position")
    ax.set_title(title)
    ax.grid(alpha=0.3)
    plt.tight_layout()
    safe_title = re.sub(r'[^a-zA-Z0-9_-]', '_', title)
    plt.savefig(out_dir / f"{safe_title}.svg", format='svg')
    plt.show()


def plot_fronts_comparison_deterministic_vs_stochastic(base_dir, fraction_threshold=2000, cmap_name="viridis"):
    """Compare travelling fronts between deterministic and stochastic models."""
    base_dir = Path(base_dir)
    det_dir = base_dir / "Coarse_Grained"
    stoch_dir = base_dir / "Stochastic"
    out_dir = base_dir / "Plots"
    out_dir.mkdir(exist_ok=True)

    params = sorted(
        set([p.name.split("_")[-1] for p in det_dir.glob("param_*")]) |
        set([p.name.split("_")[-1] for p in stoch_dir.glob("param_*")])
    )
    cmap = get_cmap(cmap_name, len(params))
    fig, ax = plt.subplots(figsize=(8, 5))

    for i, pval in enumerate(params):
        color = cmap(i / max(1, len(params) - 1))
        det_folder = next(det_dir.glob(f"param_*_{pval}/OutputValuesPopulation*"), None)
        stoch_folder = next(stoch_dir.glob(f"param_*_{pval}/MeanOutputValuesPopulation*"), None)
        if stoch_folder is None:
            stoch_folder = next(stoch_dir.glob(f"param_*_{pval}/sim_1/OutputValuesPopulation*"), None)

        det_t, det_f = track_wave_front_fraction(det_folder, fraction_threshold)
        stoch_t, stoch_f = track_wave_front_fraction(stoch_folder, fraction_threshold)

        if det_t is not None and len(det_t) > 0:
            ax.plot(det_t, det_f, color=color, lw=2.2, label=f"{pval} (deterministic)")
        if stoch_t is not None and len(stoch_t) > 0:
            ax.plot(stoch_t, stoch_f, color=color, lw=2.2, ls="--", label=f"{pval} (stochastic)")

    ax.set_xlabel("Time step")
    ax.set_ylabel("Wave front position")
    ax.set_title("Travelling fronts: deterministic vs stochastic")
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.grid(alpha=0.3)
    ax.legend(frameon=False, loc="best", ncol=2)
    plt.tight_layout()
    outpath = out_dir / "fronts_deterministic_vs_stochastic"
    plt.savefig(outpath.with_suffix(".svg"))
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
            print(f"No data found for parameter {pval}, skipping plot.")
            continue

        plt.tight_layout(rect=[0,0,1,0.95])
        out_path = out_dir / f"comparison_parameter_{pval}.svg"
        plt.savefig(out_path, format='svg')
        
        plt.close(fig)

    print(f"Comparison plots (only existing data) saved in {out_dir}")
###### DEPRECATED ######
# def plot_velocity_comparison(det, stoch, outpath=None):
#     """Compare mean front velocities (deterministic vs stochastic) across parameters."""
#     common = sorted(set(det.keys()) & set(stoch.keys()))
#     if not common:
#         print("⚠️ No common parameters for velocity comparison.")
#         return
#     x = [float(p) for p in common]
#     det_v = [det[p]["v"] for p in common]
#     stoch_v = [stoch[p]["v"] for p in common]

#     plt.figure(figsize=(7, 5))
#     plt.plot(x, det_v, '-o', label="Deterministic", color="#3A8A82")
#     plt.plot(x, stoch_v, '-s', label="Stochastic", color="#A41F84")
#     plt.xlabel("Parameter value")
#     plt.ylabel("Velocity")
#     plt.title("Velocity comparison")
#     plt.legend()
#     plt.grid(alpha=0.3)
#     plt.tight_layout()
#     if outpath:
#         plt.savefig(outpath, dpi=300)
#     plt.show()
# =========================
# --- COUNTING HELPERS ----
# =========================

def _list_time_files(folder):
    """Lista ficheros .txt ordenados por índice temporal (out000.txt, out001.txt, ...)."""
    files = [f for f in os.listdir(folder) if f.endswith(".txt")]
    files = sorted(files, key=lambda x: int(re.findall(r'\d+', x)[0]))
    files = files[0:40]
    return files

def time_series_sum(folder):
    """
    Devuelve (t, counts) donde counts[t] = suma espacial del perfil en el tiempo t.
    Ignora NaNs y recorta negativos a 0 por seguridad.
    """
    if folder is None or not Path(folder).exists():
        return None, None
    files = _list_time_files(folder)
    if not files:
        return None, None

    sums = []
    for i, fn in enumerate(files):
        y = np.loadtxt(Path(folder) / fn)
        y = np.nan_to_num(y, nan=0.0)
        y = np.maximum(y, 0.0)  # por si hay pequeños negativos numéricos
        sums.append(float(np.sum(y)))
    t = np.arange(len(sums))
    return t, np.asarray(sums)


# ===============================================
# --- LOCALIZAR CARPETAS POR PARÁMETRO/MODELO ---
# ===============================================

def _find_det_folders_for_param(det_dir, pval):
    """Devuelve (folder_normal, folder_damaged) deterministas para un valor de parámetro."""
    det_p = next(det_dir.glob(f"param_*_{pval}"), None)
    if not det_p or not det_p.exists():
        return None, None
    pop = next(det_p.glob("OutputValuesPopulation*"), None)
    dam = next(det_p.glob("OutputValuesTumour*"), None) or next(det_p.glob("OutputValuesDamaged*"), None)
    return pop, dam

def _find_stoch_folders_for_param(stoch_dir, pval):
    """
    Devuelve (folder_normal, folder_damaged) estocásticas.
    Preferimos los promedios si existen; si no, caemos a sim_1.
    """
    stoch_p = next(stoch_dir.glob(f"param_*_{pval}"), None)
    if not stoch_p or not stoch_p.exists():
        return None, None

    pop_mean = stoch_p / "MeanOutputValuesPopulation"
    if not pop_mean.exists():
        pop_mean = next(stoch_p.glob("sim_1/OutputValuesPopulation*"), None)

    dam_mean = stoch_p / "MeanOutputValuesDamaged"
    if not dam_mean.exists():
        dam_mean = next(stoch_p.glob("sim_1/OutputValuesDamaged*"), None) or next(stoch_p.glob("sim_1/OutputValuesTumour*"), None)

    return pop_mean, dam_mean


# ==========================================
# --- SERIES DE Nº CELULAS VS. TIEMPO ------
# ==========================================

def cell_counts_timeseries_for_param(base_dir, pval):
    """
    Para un valor de parámetro pval devuelve un dict:
      {
        'det': {'t': t_det, 'normal': n_det, 'damaged': d_det, 'total': tot_det},
        'stoch': {'t': t_st, 'normal': n_st, 'damaged': d_st, 'total': tot_st}
      }
    Las claves pueden faltar si no hay datos para ese modo.
    """
    base_dir = Path(base_dir)
    det_dir = base_dir / "Coarse_Grained"
    stoch_dir = base_dir / "Stochastic"

    out = {}

    # Determinista
    det_pop, det_dam = _find_det_folders_for_param(det_dir, pval)
    tN, nN = time_series_sum(det_pop)
    tD, nD = time_series_sum(det_dam)
    if tN is not None or tD is not None:
        # Alinear por longitud mínima
        if tN is None: 
            t = tD; nN = np.zeros_like(nD)
        elif tD is None:
            t = tN; nD = np.zeros_like(nN)
        else:
            m = min(len(tN), len(tD))
            t = tN[:m]
            nN = nN[:m]
            nD = nD[:m]
        out['det'] = {
            't': t,
            'tumour': nN,
            'damaged': nD,
            'total': nN + nD
        }

    # Estocástica (mean o sim_1)
    st_pop, st_dam = _find_stoch_folders_for_param(stoch_dir, pval)
    tN, nN = time_series_sum(st_pop)
    tD, nD = time_series_sum(st_dam)
    if tN is not None or tD is not None:
        if tN is None:
            t = tD; nN = np.zeros_like(nD)
        elif tD is None:
            t = tN; nD = np.zeros_like(nN)
        else:
            m = min(len(tN), len(tD))
            t = tN[:m]
            nN = nN[:m]
            nD = nD[:m]
        out['stoch'] = {
            't': t,
            'tumour': nN,
            'damaged': nD,
            'total': nN + nD
        }

    return out


# ==========================================
# --- PLOTS: Nº CELULAS VS TIEMPO ----------
# ==========================================

def plot_cell_counts_over_time(base_dir):
    """
    Para cada valor de parámetro:
      - Subplot izquierdo: determinista (normal, dañada, total)
      - Subplot derecho: estocástico (normal, dañada, total)
    Solo dibuja lo que exista. Guarda cada figura en base_dir/Plots.
    """
    base_dir = Path(base_dir)
    det_dir = base_dir / "Coarse_Grained"
    stoch_dir = base_dir / "Stochastic"
    out_dir = base_dir / "Plots"
    out_dir.mkdir(exist_ok=True)

    # recolectar parámetros
    params = sorted(
        set([p.name.split("_")[-1] for p in det_dir.glob("param_*")]) |
        set([p.name.split("_")[-1] for p in stoch_dir.glob("param_*")])
    )
    if not params:
        print("⚠️ No parameterized runs found.")
        return

    for pval in params:
        data = cell_counts_timeseries_for_param(base_dir, pval)
        has_det = 'det' in data
        has_st  = 'stoch' in data
        if not (has_det or has_st):
            continue

        # decidir layout
        ncols = 2 if (has_det and has_st) else 1
        fig, axs = plt.subplots(1, ncols, figsize=(6*ncols, 4), sharey=True)
        if ncols == 1:
            axs = [axs]

        def _plot_panel(ax, block, title):
            t = block['t']
            ax.plot(t, block['tumour'],  lw=2, label="tumour")
            ax.plot(t, block['damaged'], lw=2, ls="--", label="damaged")
            ax.plot(t, block['total'],   lw=2, ls="-.", label="total")
            ax.set_title(title, fontweight='bold')
            ax.set_xlabel("Time step")
            ax.set_ylabel("# cells (sum over grid)")
            ax.grid(alpha=0.3)
            ax.legend(frameon=False, loc="best")

        idx = 0
        if has_det:
            _plot_panel(axs[idx], data['det'], "Deterministic")
            idx += 1
        if has_st:
            _plot_panel(axs[idx], data['stoch'], "Stochastic (mean or sim_1)")

        fig.suptitle(f"Parameter = {pval}", fontsize=14, fontweight='bold')
        plt.tight_layout(rect=[0, 0, 1, 0.93])
        out_path = out_dir / f"cell_counts_time_{pval}.svg"
        plt.savefig(out_path, format="svg")
        plt.close(fig)
    print(f"✅ Saved cell-count time series in {out_dir}")
