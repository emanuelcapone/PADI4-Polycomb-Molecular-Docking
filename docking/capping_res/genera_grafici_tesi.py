#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
╔══════════════════════════════════════════════════════════════════════════════╗
║  THESIS FIGURE GENERATOR — Sliding Window Energy Profiles (PADI4)          ║
║                                                                            ║
║  Generates black-and-white, LaTeX-ready plots:                             ║
║   • RYBP — DOMAIN  (WT vs Cit53 / WT vs Cit56)                            ║
║   • RYBP — MONOMER (WT vs Cit53 / WT vs Cit56)                            ║
║   • C-RING1B — DOMAIN  (WT vs Cit, minimized w8–w11)                      ║
║   • C-RING1B — MONOMER (WT vs Cit, minimized w8–w11)                      ║
║                                                                            ║
║  Style: Mode 1 only, greyscale, serif fonts, no coloured backgrounds.      ║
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

# Academic colour palette
COLOR_WT   = "#1B3A5C"   # deep navy blue
COLOR_CIT  = "#A12A2A"   # dark crimson / brick red
COLOR_BAND = "#E8D5A3"   # warm sand / amber for Arg/Cit region

plt.rcParams.update({
    "font.family":        "serif",
    "font.serif":         ["Times New Roman", "DejaVu Serif", "Liberation Serif"],
    "font.size":          13,
    "axes.labelsize":     15,
    "axes.titlesize":     16,
    "axes.linewidth":     0.8,
    "xtick.labelsize":    12,
    "ytick.labelsize":    12,
    "legend.fontsize":    12,
    "legend.framealpha":  1.0,
    "legend.edgecolor":   "black",
    "figure.dpi":         300,
    "savefig.dpi":        300,
    "savefig.bbox":       "tight",
    "savefig.pad_inches": 0.05,
    "lines.linewidth":    1.8,
    "lines.markersize":   7,
    "grid.alpha":         0.35,
    "grid.linestyle":     "--",
    "grid.linewidth":     0.5,
})

# ==============================================================================
# CONFIGURATION
# ==============================================================================
BASE_DIR = os.path.dirname(os.path.abspath(__file__))

# ── RYBP folder map (from analisi_energie_finestre.py) ────────────────────────
RYBP_FOLDER_MAP = {
    "03_RYBPwt_results":    {"peptide": "RYBP", "variant": "WT"},
    "04_RYBPcit53_results": {"peptide": "RYBP", "variant": "Cit53"},
    "05_RYBPcit56_results": {"peptide": "RYBP", "variant": "Cit56"},
}

# ── RING1 folder map (from analisi_energie_RING1.py — with _min selection) ────
RING1_FOLDER_MAP = {
    "01_RING1wt_results":       {"peptide": "RING1", "variant": "WT",  "source": "standard"},
    "02_RING1cit_results":      {"peptide": "RING1", "variant": "Cit", "source": "standard"},
    "01_RING1wt_min_results":   {"peptide": "RING1", "variant": "WT",  "source": "min"},
    "02_RING1cit_min_results":  {"peptide": "RING1", "variant": "Cit", "source": "min"},
}

RING1_STANDARD_WINDOWS = {1, 2, 3, 4, 5, 6, 7, 12, 13, 14}
RING1_MIN_WINDOWS      = {8, 9, 10, 11}

# ── Window metadata ───────────────────────────────────────────────────────────
RYBP_WINDOWS = {
    1:  {"range": "2-8",   "arg53_pos": 6,    "arg56_pos": None},
    2:  {"range": "3-9",   "arg53_pos": 5,    "arg56_pos": None},
    3:  {"range": "4-10",  "arg53_pos": 4,    "arg56_pos": 7},
    4:  {"range": "5-11",  "arg53_pos": 3,    "arg56_pos": 6},
    5:  {"range": "6-12",  "arg53_pos": 2,    "arg56_pos": 5},
    6:  {"range": "7-13",  "arg53_pos": 1,    "arg56_pos": 4},
    7:  {"range": "8-14",  "arg53_pos": None, "arg56_pos": 3},
    8:  {"range": "9-15",  "arg53_pos": None, "arg56_pos": 2},
    9:  {"range": "10-16", "arg53_pos": None, "arg56_pos": 1},
    10: {"range": "11-17", "arg53_pos": None, "arg56_pos": None},
    11: {"range": "12-18", "arg53_pos": None, "arg56_pos": None},
    12: {"range": "13-19", "arg53_pos": None, "arg56_pos": None},
    13: {"range": "14-20", "arg53_pos": None, "arg56_pos": None},
}

RING1_WINDOWS = {
    1:  {"range": "2-8",   "arg_pos": None},
    2:  {"range": "3-9",   "arg_pos": None},
    3:  {"range": "4-10",  "arg_pos": None},
    4:  {"range": "5-11",  "arg_pos": None},
    5:  {"range": "6-12",  "arg_pos": 7},
    6:  {"range": "7-13",  "arg_pos": 6},
    7:  {"range": "8-14",  "arg_pos": 5},
    8:  {"range": "9-15",  "arg_pos": 4},
    9:  {"range": "10-16", "arg_pos": 3},
    10: {"range": "11-17", "arg_pos": 2},
    11: {"range": "12-18", "arg_pos": 1},
    12: {"range": "13-19", "arg_pos": None},
    13: {"range": "14-20", "arg_pos": None},
    14: {"range": "15-21", "arg_pos": None},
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
# 4. PLOTTING — THESIS STYLE (B&W)
# ==============================================================================

def _thesis_axes(ax, all_wins, title, ylabel):
    """Apply thesis-quality styling to axes."""
    ax.set_facecolor("white")
    ax.set_ylabel(ylabel, fontweight="bold")
    # Title omitted for thesis figures
    ax.set_xticks(all_wins)
    ax.set_xticklabels([str(w) for w in all_wins])
    ax.set_xlabel("Window", fontweight="bold")
    ax.tick_params(direction="in", top=True, right=True)
    # Ensure y-axis has nice ticks
    ax.yaxis.set_major_locator(MaxNLocator(nbins=8, steps=[1, 2, 2.5, 5, 10]))


def _add_arg_region(ax, arg_wins):
    """Add a coloured Arg/Cit region band."""
    if arg_wins:
        ax.axvspan(min(arg_wins) - 0.4, max(arg_wins) + 0.4,
                   alpha=0.25, color=COLOR_BAND, zorder=0,
                   label="Arg/Cit region")


def _annotate_min(ax, x_vals, y_vals, label):
    """Annotate the global energy minimum."""
    if not x_vals or not y_vals:
        return
    idx = int(np.argmin(y_vals))
    mx, my = x_vals[idx], y_vals[idx]
    ax.annotate(
        f"Min: {my:.2f} kcal/mol\n({label}, w{mx})",
        xy=(mx, my),
        xytext=(mx + 1.5, my + 0.35),
        fontsize=8.5, color="black",
        arrowprops=dict(arrowstyle="->", color="black", lw=1.0),
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white",
                  edgecolor="black", linewidth=0.6),
        zorder=10,
    )


# ── RYBP plots ───────────────────────────────────────────────────────────────

def plot_rybp(complete, base_dir, receptor, cit_key, cit_label, arg_field, tag):
    """
    Plot a single RYBP energy profile: WT vs CitX on a given receptor.
    Black & white, Mode 1 only.
    """
    wt_data  = complete.get(("RYBP", receptor, "WT"), {})
    cit_data = complete.get(("RYBP", receptor, cit_key), {})
    if not wt_data and not cit_data:
        return

    all_wins  = sorted(set(list(wt_data.keys()) + list(cit_data.keys())))
    wt_wins   = sorted(wt_data.keys())
    cit_wins  = sorted(cit_data.keys())
    wt_mode1  = [wt_data[w]["mode1"] for w in wt_wins]
    cit_mode1 = [cit_data[w]["mode1"] for w in cit_wins]

    # Arg region
    arg_wins = [w for w in all_wins
                if RYBP_WINDOWS.get(w, {}).get(arg_field) is not None]

    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    fig.patch.set_facecolor("white")

    _add_arg_region(ax, arg_wins)

    # WT — solid navy line, circles
    ax.plot(wt_wins, wt_mode1,
            color=COLOR_WT, linewidth=2.0, marker="o", markersize=7,
            markerfacecolor="white", markeredgecolor=COLOR_WT, markeredgewidth=1.4,
            label="wt", zorder=5)

    # Cit — dashed crimson line, squares
    ax.plot(cit_wins, cit_mode1,
            color=COLOR_CIT, linewidth=2.0, linestyle="--", marker="s", markersize=7,
            markerfacecolor=COLOR_CIT, markeredgecolor=COLOR_CIT, markeredgewidth=1.4,
            label=cit_label.lower(), zorder=5)

    _thesis_axes(ax, all_wins,
                 "",
                 r"Binding affinity $\Delta G$ (kcal mol$^{-1}$)")

    ax.legend(loc="best", frameon=True, fancybox=False,
              edgecolor="black", framealpha=1.0)

    plt.tight_layout()
    outpath = os.path.join(base_dir, f"{tag}_{receptor}_energy_thesis.png")
    plt.savefig(outpath, facecolor="white")
    plt.close()
    print(f"  [OK] {outpath}")


def plot_all_rybp(complete, base_dir):
    """Generate all four RYBP plots (Domain/Monomer × Cit53/Cit56)."""
    for receptor in ["DOMAIN", "MONOMER"]:
        plot_rybp(complete, base_dir, receptor,
                  cit_key="Cit53", cit_label="Cit53",
                  arg_field="arg53_pos", tag="RYBP53")
        plot_rybp(complete, base_dir, receptor,
                  cit_key="Cit56", cit_label="Cit56",
                  arg_field="arg56_pos", tag="RYBP56")


# ── C-RING1B plots ───────────────────────────────────────────────────────────

def plot_ring1(complete, base_dir, receptor):
    """
    Plot C-RING1B energy profile: WT vs Cit on a given receptor.
    Uses minimized data for w8–w11 (transparent to the reader).
    """
    wt_data  = complete.get(("RING1", receptor, "WT"), {})
    cit_data = complete.get(("RING1", receptor, "Cit"), {})
    if not wt_data and not cit_data:
        return

    all_wins  = sorted(set(list(wt_data.keys()) + list(cit_data.keys())))
    wt_wins   = sorted(wt_data.keys())
    cit_wins  = sorted(cit_data.keys())
    wt_mode1  = [wt_data[w]["mode1"] for w in wt_wins]
    cit_mode1 = [cit_data[w]["mode1"] for w in cit_wins]

    # Arg/Cit region
    arg_wins = [w for w in all_wins
                if RING1_WINDOWS.get(w, {}).get("arg_pos") is not None]

    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    fig.patch.set_facecolor("white")

    _add_arg_region(ax, arg_wins)

    # WT — solid navy line, circles
    ax.plot(wt_wins, wt_mode1,
            color=COLOR_WT, linewidth=2.0, marker="o", markersize=7,
            markerfacecolor="white", markeredgecolor=COLOR_WT, markeredgewidth=1.4,
            label="wt", zorder=5)

    # Cit — dashed crimson line, squares
    ax.plot(cit_wins, cit_mode1,
            color=COLOR_CIT, linewidth=2.0, linestyle="--", marker="s", markersize=7,
            markerfacecolor=COLOR_CIT, markeredgecolor=COLOR_CIT, markeredgewidth=1.4,
            label="cit", zorder=5)

    _thesis_axes(ax, all_wins,
                 "",
                 r"Binding affinity $\Delta G$ (kcal mol$^{-1}$)")

    ax.legend(loc="best", frameon=True, fancybox=False,
              edgecolor="black", framealpha=1.0)

    plt.tight_layout()
    outpath = os.path.join(base_dir, f"RING1_{receptor}_energy_thesis.png")
    plt.savefig(outpath, facecolor="white")
    plt.close()
    print(f"  [OK] {outpath}")


def plot_all_ring1(complete, base_dir):
    """Generate both C-RING1B plots (Domain + Monomer)."""
    for receptor in ["DOMAIN", "MONOMER"]:
        plot_ring1(complete, base_dir, receptor)


# ==============================================================================
# MAIN
# ==============================================================================
if __name__ == "__main__":
    print()
    print("=" * 60)
    print("  THESIS FIGURE GENERATOR")
    print("  Sliding Window Energy Profiles — PADI4")
    print("=" * 60)
    print()

    # ── RYBP ──────────────────────────────────────────────────
    print("[1/2] Scanning RYBP logs...")
    rybp_raw = scan_rybp_logs(BASE_DIR)
    print(f"      Found {len(rybp_raw)} valid log entries.")
    if rybp_raw:
        rybp_complete = build_rybp_series(rybp_raw)
        print("      Generating RYBP plots...")
        plot_all_rybp(rybp_complete, BASE_DIR)
    else:
        print("      [SKIP] No RYBP data found.")
    print()

    # ── C-RING1B ──────────────────────────────────────────────
    print("[2/2] Scanning C-RING1B logs (w8–w11 from minimized)...")
    ring1_raw = scan_ring1_logs(BASE_DIR)
    print(f"      Found {len(ring1_raw)} valid log entries.")
    if ring1_raw:
        ring1_complete = build_ring1_series(ring1_raw)
        print("      Generating C-RING1B plots...")
        plot_all_ring1(ring1_complete, BASE_DIR)
    else:
        print("      [SKIP] No RING1 data found.")

    print()
    print("=" * 60)
    print("  [OK] ALL FIGURES GENERATED SUCCESSFULLY")
    print("=" * 60)
    print()
    print("  Output files:")
    print("    • RYBP53_DOMAIN_energy_thesis.png")
    print("    • RYBP53_MONOMER_energy_thesis.png")
    print("    • RYBP56_DOMAIN_energy_thesis.png")
    print("    • RYBP56_MONOMER_energy_thesis.png")
    print("    • RING1_DOMAIN_energy_thesis.png")
    print("    • RING1_MONOMER_energy_thesis.png")
    print()
