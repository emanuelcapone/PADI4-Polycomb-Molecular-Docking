#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
╔══════════════════════════════════════════════════════════════════════════════╗
║  THESIS FIGURE GENERATOR — Attached Vertical Panels (A: Top, B: Bottom)     ║
║  Sliding Window Energy Profiles (PADI4)                                     ║
║                                                                            ║
║  Generates publication-quality figures with touching panels (hspace = 0):   ║
║   • Fig 1: C-RING1B (WT vs Cit)   — Top: (A), Bottom: (B)                   ║
║   • Fig 2: RYBP (WT vs Cit53)     — Top: (A), Bottom: (B)                   ║
║   • Fig 3: RYBP (WT vs Cit56)     — Top: (A), Bottom: (B)                   ║
║                                                                            ║
║  Panels: (A) = Complete Monomer, (B) = Catalytic Domain                     ║
║  Labels "(A)" and "(B)" placed inside the plot area                        ║
║  Single shared X-axis on bottom with central peptide residue numbers         ║
║  Style: LaTeX / thesis ready, 300 DPI, serif fonts, publication palette.     ║
╚══════════════════════════════════════════════════════════════════════════════╝
"""

import os
import re
import sys
import glob
import numpy as np

# --- Matplotlib with non-interactive backend ---
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

# ==============================================================================
# GLOBAL PLOT STYLE — LaTeX-ready, academic colour palette
# ==============================================================================

COLOR_WT   = "#1B3A5C"   # deep navy blue
COLOR_CIT  = "#A12A2A"   # dark crimson / brick red
COLOR_BAND = "#E8D5A3"   # warm sand / amber for Arg/Cit region

plt.rcParams.update({
    "font.family":        "serif",
    "font.serif":         ["Times New Roman", "DejaVu Serif", "Liberation Serif"],
    "font.size":          12,
    "axes.labelsize":     13,
    "axes.titlesize":     14,
    "axes.linewidth":     1.0,
    "xtick.labelsize":    11,
    "ytick.labelsize":    11,
    "legend.fontsize":    10.5,
    "legend.framealpha":  0.95,
    "legend.edgecolor":   "black",
    "figure.dpi":         300,
    "savefig.dpi":        300,
    "savefig.bbox":       "tight",
    "savefig.pad_inches": 0.08,
    "lines.linewidth":    1.9,
    "lines.markersize":   6.5,
    "grid.alpha":         0.28,
    "grid.linestyle":     "--",
    "grid.linewidth":     0.5,
})

# ==============================================================================
# CONFIGURATION
# ==============================================================================
BASE_DIR = os.path.dirname(os.path.abspath(__file__))

# ── RYBP folder map ───────────────────────────────────────────────────────────
RYBP_FOLDER_MAP = {
    "03_RYBPwt_results":    {"peptide": "RYBP", "variant": "WT"},
    "04_RYBPcit53_results": {"peptide": "RYBP", "variant": "Cit53"},
    "05_RYBPcit56_results": {"peptide": "RYBP", "variant": "Cit56"},
}

# ── RING1 folder map (with _min selection for w8-w11) ────────────────────────
RING1_FOLDER_MAP = {
    "01_RING1wt_results":       {"peptide": "RING1", "variant": "WT",  "source": "standard"},
    "02_RING1cit_results":      {"peptide": "RING1", "variant": "Cit", "source": "standard"},
    "01_RING1wt_min_results":   {"peptide": "RING1", "variant": "WT",  "source": "min"},
    "02_RING1cit_min_results":  {"peptide": "RING1", "variant": "Cit", "source": "min"},
}

RING1_STANDARD_WINDOWS = {1, 2, 3, 4, 5, 6, 7, 12, 13, 14}
RING1_MIN_WINDOWS      = {8, 9, 10, 11}

# ── Window metadata: mapping window -> range, central residue, Arg positions ──
# 7-mer windows: central residue in native sequence numbering
# RYBP: residues 51 to 63 (windows 1-13)
# C-RING1B: residues 224 to 237 (windows 1-14)

RYBP_WINDOWS = {
    1:  {"range": "48-54", "central_res": 51, "arg53_pos": 6,    "arg56_pos": None},
    2:  {"range": "49-55", "central_res": 52, "arg53_pos": 5,    "arg56_pos": None},
    3:  {"range": "50-56", "central_res": 53, "arg53_pos": 4,    "arg56_pos": 7},
    4:  {"range": "51-57", "central_res": 54, "arg53_pos": 3,    "arg56_pos": 6},
    5:  {"range": "52-58", "central_res": 55, "arg53_pos": 2,    "arg56_pos": 5},
    6:  {"range": "53-59", "central_res": 56, "arg53_pos": 1,    "arg56_pos": 4},
    7:  {"range": "54-60", "central_res": 57, "arg53_pos": None, "arg56_pos": 3},
    8:  {"range": "55-61", "central_res": 58, "arg53_pos": None, "arg56_pos": 2},
    9:  {"range": "56-62", "central_res": 59, "arg53_pos": None, "arg56_pos": 1},
    10: {"range": "57-63", "central_res": 60, "arg53_pos": None, "arg56_pos": None},
    11: {"range": "58-64", "central_res": 61, "arg53_pos": None, "arg56_pos": None},
    12: {"range": "59-65", "central_res": 62, "arg53_pos": None, "arg56_pos": None},
    13: {"range": "60-66", "central_res": 63, "arg53_pos": None, "arg56_pos": None},
}

RING1_WINDOWS = {
    1:  {"range": "221-227", "central_res": 224, "arg_pos": None},
    2:  {"range": "222-228", "central_res": 225, "arg_pos": None},
    3:  {"range": "223-229", "central_res": 226, "arg_pos": None},
    4:  {"range": "224-230", "central_res": 227, "arg_pos": None},
    5:  {"range": "225-231", "central_res": 228, "arg_pos": 7},
    6:  {"range": "226-232", "central_res": 229, "arg_pos": 6},
    7:  {"range": "227-233", "central_res": 230, "arg_pos": 5},
    8:  {"range": "228-234", "central_res": 231, "arg_pos": 4},
    9:  {"range": "229-235", "central_res": 232, "arg_pos": 3},
    10: {"range": "230-236", "central_res": 233, "arg_pos": 2},
    11: {"range": "231-237", "central_res": 234, "arg_pos": 1},
    12: {"range": "232-238", "central_res": 235, "arg_pos": None},
    13: {"range": "233-239", "central_res": 236, "arg_pos": None},
    14: {"range": "234-240", "central_res": 237, "arg_pos": None},
}


# ==============================================================================
# 1. VINA LOG PARSER
# ==============================================================================
def parse_vina_log(filepath):
    """Parse an AutoDock Vina .log file and extract binding affinities."""
    affinities = []
    in_results = False

    with open(filepath, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            stripped = line.strip()
            if stripped.startswith("-----+"):
                in_results = True
                continue
            if in_results and stripped:
                parts = stripped.split()
                if len(parts) >= 2:
                    try:
                        int(parts[0])
                        affinities.append(float(parts[1]))
                    except ValueError:
                        in_results = False
            elif in_results and not stripped:
                in_results = False

    return affinities


# ==============================================================================
# 2. SCAN LOG FILES
# ==============================================================================
def scan_rybp_logs(base_dir):
    """Scan RYBP log folders and return raw data entries."""
    results = []
    for folder_name, meta in RYBP_FOLDER_MAP.items():
        logs_dir = os.path.join(base_dir, folder_name, "logs")
        if not os.path.isdir(logs_dir):
            print(f"  [WARNING] Directory not found: {logs_dir}")
            continue
        for log_path in sorted(glob.glob(os.path.join(logs_dir, "*.log"))):
            filename = os.path.basename(log_path)
            win_match = re.search(r"_w(\d+)_", filename)
            if not win_match:
                continue
            win_num = int(win_match.group(1))
            if "DOMAIN" in filename.upper():
                receptor = "DOMAIN"
            elif "MONOMER" in filename.upper():
                receptor = "MONOMER"
            else:
                continue
            affinities = parse_vina_log(log_path)
            if not affinities:
                continue
            results.append({
                "peptide":  meta["peptide"],
                "variant":  meta["variant"],
                "window":   win_num,
                "receptor": receptor,
                "mode1":    affinities[0],
            })
    return results


def scan_ring1_logs(base_dir):
    """Scan RING1 log folders with min/standard selection."""
    results = []
    for folder_name, meta in RING1_FOLDER_MAP.items():
        logs_dir = os.path.join(base_dir, folder_name, "logs")
        if not os.path.isdir(logs_dir):
            print(f"  [WARNING] Directory not found: {logs_dir}")
            continue
        accepted = RING1_STANDARD_WINDOWS if meta["source"] == "standard" else RING1_MIN_WINDOWS
        for log_path in sorted(glob.glob(os.path.join(logs_dir, "*.log"))):
            filename = os.path.basename(log_path)
            win_match = re.search(r"_w(\d+)_", filename)
            if not win_match:
                continue
            win_num = int(win_match.group(1))
            if win_num not in accepted:
                continue
            if "DOMAIN" in filename.upper():
                receptor = "DOMAIN"
            elif "MONOMER" in filename.upper():
                receptor = "MONOMER"
            else:
                continue
            affinities = parse_vina_log(log_path)
            if not affinities:
                continue
            results.append({
                "peptide":  meta["peptide"],
                "variant":  meta["variant"],
                "window":   win_num,
                "receptor": receptor,
                "mode1":    affinities[0],
            })
    return results


# ==============================================================================
# 3. BUILD COMPLETE SERIES
# ==============================================================================
def build_rybp_series(raw_data):
    """Build complete RYBP series (WT, Cit53, Cit56) per receptor."""
    organized = {}
    for e in raw_data:
        key = (e["receptor"], e["variant"])
        organized.setdefault(key, {})[e["window"]] = e

    complete = {}
    for receptor in ["DOMAIN", "MONOMER"]:
        wt_all = organized.get((receptor, "WT"), {})
        cit53_sp = organized.get((receptor, "Cit53"), {})
        cit56_sp = organized.get((receptor, "Cit56"), {})

        # WT series
        complete[("RYBP", receptor, "WT")] = {w: wt_all[w] for w in sorted(wt_all)}

        # Cit53 series: use Cit53-specific where available, else WT
        cit53_s = {}
        for w in sorted(set(list(cit53_sp.keys()) + list(wt_all.keys()))):
            if w in cit53_sp:
                cit53_s[w] = cit53_sp[w].copy()
            elif w in wt_all:
                cit53_s[w] = wt_all[w].copy()
                cit53_s[w]["variant"] = "Cit53"
        complete[("RYBP", receptor, "Cit53")] = cit53_s

        # Cit56 series: use Cit56-specific where available, else WT
        cit56_s = {}
        for w in sorted(set(list(cit56_sp.keys()) + list(wt_all.keys()))):
            if w in cit56_sp:
                cit56_s[w] = cit56_sp[w].copy()
            elif w in wt_all:
                cit56_s[w] = wt_all[w].copy()
                cit56_s[w]["variant"] = "Cit56"
        complete[("RYBP", receptor, "Cit56")] = cit56_s

    return complete


def build_ring1_series(raw_data):
    """Build complete RING1 series (WT, Cit) per receptor."""
    organized = {}
    for e in raw_data:
        key = (e["receptor"], e["variant"])
        organized.setdefault(key, {})[e["window"]] = e

    complete = {}
    for receptor in ["DOMAIN", "MONOMER"]:
        wt_all = organized.get((receptor, "WT"), {})
        cit_sp = organized.get((receptor, "Cit"), {})

        all_wins = sorted(set(list(wt_all.keys()) + list(cit_sp.keys())))

        wt_series = {w: wt_all[w] for w in all_wins if w in wt_all}

        cit_series = {}
        for w in all_wins:
            if w in cit_sp:
                cit_series[w] = cit_sp[w].copy()
            elif w in wt_all:
                cit_series[w] = wt_all[w].copy()
                cit_series[w]["variant"] = "Cit"

        complete[("RING1", receptor, "WT")]  = wt_series
        complete[("RING1", receptor, "Cit")] = cit_series

    return complete


# ==============================================================================
# 4. PLOTTING — ATTACHED VERTICAL PANELS (A: Monomer, B: Domain)
# ==============================================================================

def _draw_series_on_panel(ax, wt_data, cit_data, windows_meta, arg_field, cit_label):
    """Draw WT, Cit, and Arg/Cit region on a specific panel axis."""
    all_wins = sorted(windows_meta.keys())
    
    # Map window numbers to central residue numbers (filtered by windows_meta)
    wt_wins   = [w for w in sorted(wt_data.keys()) if w in windows_meta]
    cit_wins  = [w for w in sorted(cit_data.keys()) if w in windows_meta]
    
    wt_x   = [windows_meta[w]["central_res"] for w in wt_wins]
    wt_y   = [wt_data[w]["mode1"] for w in wt_wins]
    cit_x  = [windows_meta[w]["central_res"] for w in cit_wins]
    cit_y  = [cit_data[w]["mode1"] for w in cit_wins]

    # Identify central residues that belong to windows containing the Arg/Cit modification
    arg_x_res = [windows_meta[w]["central_res"] for w in all_wins
                 if windows_meta.get(w, {}).get(arg_field) is not None]

    # Arg/Cit highlight band (no legend entry)
    if arg_x_res:
        ax.axvspan(min(arg_x_res) - 0.45, max(arg_x_res) + 0.45,
                   alpha=0.28, color=COLOR_BAND, zorder=0)

    # WT — solid navy line, circles
    ax.plot(wt_x, wt_y,
            color=COLOR_WT, linewidth=2.0, marker="o", markersize=7,
            markerfacecolor="white", markeredgecolor=COLOR_WT, markeredgewidth=1.5,
            label="wt", zorder=5)

    # Cit — dashed crimson line, squares
    ax.plot(cit_x, cit_y,
            color=COLOR_CIT, linewidth=2.0, linestyle="--", marker="s", markersize=7,
            markerfacecolor=COLOR_CIT, markeredgecolor=COLOR_CIT, markeredgewidth=1.5,
            label=cit_label.lower(), zorder=5)

    return wt_y + cit_y


def plot_attached_vertical_figure(complete, base_dir, system_key, cit_key, cit_label, windows_meta, arg_field, out_filename):
    """
    Generate a 2-panel vertical attached figure (hspace = 0) sharing a single x-axis:
      - Top panel: Monomer, labeled '(A)' inside plot
      - Bottom panel: Domain, labeled '(B)' inside plot
    Each panel gets its own independent Y-axis scale for best readability.
    Labels (A)/(B) and legends are placed consistently in the same corners
    across both panels, chosen to minimise interference with data.
    """
    monomer_wt  = complete.get((system_key, "MONOMER", "WT"), {})
    monomer_cit = complete.get((system_key, "MONOMER", cit_key), {})
    domain_wt   = complete.get((system_key, "DOMAIN", "WT"), {})
    domain_cit  = complete.get((system_key, "DOMAIN", cit_key), {})

    if not (monomer_wt or monomer_cit) and not (domain_wt or domain_cit):
        print(f"  [SKIP] No data found for {system_key} - {cit_label}")
        return

    all_wins = sorted(windows_meta.keys())
    x_res_list = [windows_meta[w]["central_res"] for w in all_wins]

    fig, (ax_monomer, ax_domain) = plt.subplots(
        2, 1, figsize=(7.2, 7.8), sharex=True,
        gridspec_kw={"hspace": 0.0}
    )
    fig.patch.set_facecolor("white")

    # ── Draw data on both panels first ────────────────────────
    y_vals_monomer = _draw_series_on_panel(
        ax_monomer, monomer_wt, monomer_cit, windows_meta, arg_field, cit_label
    )
    y_vals_domain = _draw_series_on_panel(
        ax_domain, domain_wt, domain_cit, windows_meta, arg_field, cit_label
    )

    # ── Unified corner analysis across BOTH panels ────────────
    # Collect (x, y) pairs for both panels, normalised to [0,1] range
    def _top_density(y_vals, wt_data, cit_data, windows_meta):
        """Count data points in the top-30% band on left vs right half."""
        all_w = [w for w in sorted(set(list(wt_data.keys()) + list(cit_data.keys()))) if w in windows_meta]
        if not y_vals or not all_w:
            return 0, 0
        mid_x = (min(x_res_list) + max(x_res_list)) / 2.0
        y_max, y_min = max(y_vals), min(y_vals)
        threshold = y_max - 0.30 * (y_max - y_min)
        
        # Build paired (x, y) for each data point
        pairs = []
        for w in sorted(wt_data.keys()):
            if w in windows_meta:
                pairs.append((windows_meta[w]["central_res"], wt_data[w]["mode1"]))
        for w in sorted(cit_data.keys()):
            if w in windows_meta:
                pairs.append((windows_meta[w]["central_res"], cit_data[w]["mode1"]))
        
        left_top = sum(1 for x, y in pairs if x < mid_x and y >= threshold)
        right_top = sum(1 for x, y in pairs if x >= mid_x and y >= threshold)
        return left_top, right_top

    m_left, m_right = _top_density(y_vals_monomer, monomer_wt, monomer_cit, windows_meta)
    d_left, d_right = _top_density(y_vals_domain, domain_wt, domain_cit, windows_meta)
    
    # Combined score: pick the side with least combined top-density for labels
    total_left  = m_left + d_left
    total_right = m_right + d_right
    
    if total_left <= total_right:
        label_side  = "left"
        legend_side = "right"
    else:
        label_side  = "right"
        legend_side = "left"
    
    label_x  = 0.04 if label_side == "left" else 0.96
    label_ha = "left" if label_side == "left" else "right"
    legend_loc = "upper " + legend_side

    # ── Helper: set independent Y-limits with headroom ────────
    def _set_independent_ylim(ax, y_vals):
        if not y_vals:
            return
        y_min, y_max = min(y_vals), max(y_vals)
        y_range = y_max - y_min if y_max != y_min else 0.5
        ax.set_ylim(y_min - 0.10 * y_range, y_max + 0.28 * y_range)

    # ── Panel (A): Monomer (Top) ──────────────────────────────
    ax_monomer.set_facecolor("white")
    ax_monomer.set_ylabel(r"Binding affinity (kcal mol$^{-1}$)", fontweight="bold")
    ax_monomer.tick_params(direction="in", top=True, right=True, bottom=False, left=True, labelbottom=False)
    ax_monomer.yaxis.set_major_locator(MaxNLocator(nbins=6, prune="lower", steps=[1, 2, 2.5, 5, 10]))
    _set_independent_ylim(ax_monomer, y_vals_monomer)
    
    ax_monomer.text(
        label_x, 0.93, "(A)",
        transform=ax_monomer.transAxes,
        fontsize=14, fontweight="bold",
        va="top", ha=label_ha, zorder=10
    )
    ax_monomer.legend(loc=legend_loc, frameon=True, fancybox=False,
                      edgecolor="black", framealpha=0.95,
                      fontsize=9, handlelength=1.6, handletextpad=0.4,
                      borderpad=0.35, labelspacing=0.3)

    # ── Panel (B): Domain (Bottom) ─────────────────────────────
    ax_domain.set_facecolor("white")
    ax_domain.set_ylabel(r"Binding affinity (kcal mol$^{-1}$)", fontweight="bold")
    ax_domain.set_xticks(x_res_list)
    ax_domain.set_xticklabels([str(r) for r in x_res_list])
    ax_domain.set_xlabel("Residue number", fontweight="bold")
    ax_domain.tick_params(direction="in", top=False, right=True, bottom=True, left=True)
    ax_domain.yaxis.set_major_locator(MaxNLocator(nbins=6, prune="upper", steps=[1, 2, 2.5, 5, 10]))
    _set_independent_ylim(ax_domain, y_vals_domain)
    
    ax_domain.text(
        label_x, 0.93, "(B)",
        transform=ax_domain.transAxes,
        fontsize=14, fontweight="bold",
        va="top", ha=label_ha, zorder=10
    )
    ax_domain.legend(loc=legend_loc, frameon=True, fancybox=False,
                     edgecolor="black", framealpha=0.95,
                     fontsize=9, handlelength=1.6, handletextpad=0.4,
                     borderpad=0.35, labelspacing=0.3)

    # X-limits (shared)
    ax_monomer.set_xlim(min(x_res_list) - 0.55, max(x_res_list) + 0.55)
    ax_domain.set_xlim(min(x_res_list) - 0.55, max(x_res_list) + 0.55)

    fig.align_ylabels([ax_monomer, ax_domain])

    outpath = os.path.join(base_dir, out_filename)
    plt.savefig(outpath, facecolor="white")
    plt.close()
    print(f"  [OK] Saved: {outpath}")


# ==============================================================================
# MAIN EXECUTION
# ==============================================================================
def main():
    print()
    print("=" * 70)
    print("  ATTACHED VERTICAL FIGURE GENERATOR (Panel A: Top, Panel B: Bottom)")
    print("  Sliding Window Energy Profiles — PADI4")
    print("=" * 70)
    print()

    # 1. RING1 / C-RING1B
    print("[1/3] Processing C-RING1B (WT vs Cit)...")
    ring1_raw = scan_ring1_logs(BASE_DIR)
    print(f"      Found {len(ring1_raw)} valid log entries (minimized for w8–w11).")
    if ring1_raw:
        ring1_complete = build_ring1_series(ring1_raw)
        plot_attached_vertical_figure(
            complete=ring1_complete,
            base_dir=BASE_DIR,
            system_key="RING1",
            cit_key="Cit",
            cit_label="Cit",
            windows_meta=RING1_WINDOWS,
            arg_field="arg_pos",
            out_filename="RING1B_energy_coupled.png"
        )
    else:
        print("      [SKIP] No RING1 data found.")
    print()

    # 2. RYBP Cit53
    print("[2/3] Processing RYBP (WT vs Cit53)...")
    rybp_raw = scan_rybp_logs(BASE_DIR)
    print(f"      Found {len(rybp_raw)} valid log entries.")
    if rybp_raw:
        rybp_complete = build_rybp_series(rybp_raw)
        plot_attached_vertical_figure(
            complete=rybp_complete,
            base_dir=BASE_DIR,
            system_key="RYBP",
            cit_key="Cit53",
            cit_label="Cit53",
            windows_meta=RYBP_WINDOWS,
            arg_field="arg53_pos",
            out_filename="RYBP53_energy_coupled.png"
        )
        print()

        # 3. RYBP Cit56
        print("[3/3] Processing RYBP (WT vs Cit56)...")
        plot_attached_vertical_figure(
            complete=rybp_complete,
            base_dir=BASE_DIR,
            system_key="RYBP",
            cit_key="Cit56",
            cit_label="Cit56",
            windows_meta=RYBP_WINDOWS,
            arg_field="arg56_pos",
            out_filename="RYBP56_energy_coupled.png"
        )
    else:
        print("      [SKIP] No RYBP data found.")

    print()
    print("=" * 70)
    print("  [OK] ALL COUPLED FIGURES GENERATED SUCCESSFULLY")
    print("=" * 70)
    print()
    print("  Output files generated:")
    print("    • RING1B_energy_coupled.png  (Top: (A) Monomer, Bottom: (B) Domain)")
    print("    • RYBP53_energy_coupled.png  (Top: (A) Monomer, Bottom: (B) Domain)")
    print("    • RYBP56_energy_coupled.png  (Top: (A) Monomer, Bottom: (B) Domain)")
    print()


if __name__ == "__main__":
    main()
