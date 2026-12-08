#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
╔══════════════════════════════════════════════════════════════════════════════╗
║  ANALISI ENERGETICA COMPLETA — Sliding Windows AutoDock Vina (PADI4)       ║
║                                                                            ║
║  Peptidi: RING1 (WT vs Cit) e RYBP (WT vs Cit53 vs Cit56)                ║
║                                                                            ║
║  Output:                                                                   ║
║   1. File di testo con tabelle complete per ogni peptide/recettore          ║
║   2. File CSV master con tutti i dati                                       ║
║   3. Grafici comparativi ad alta risoluzione per ciascun peptide            ║
║      (WT e Cit sovrapposti), separati per DOMAIN e MONOMER                 ║
╚══════════════════════════════════════════════════════════════════════════════╝
"""

import os
import re
import sys
import glob
import numpy as np
from datetime import datetime

# --- Matplotlib con backend non interattivo per compatibilità ---
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import matplotlib.patheffects as pe

# ==============================================================================
# CONFIGURAZIONE
# ==============================================================================
BASE_DIR = os.path.dirname(os.path.abspath(__file__))
OUTPUT_TXT = os.path.join(BASE_DIR, "report_energie_completo.txt")
OUTPUT_CSV = os.path.join(BASE_DIR, "report_energie_completo.csv")

# Mappatura delle cartelle => sistema / variante
FOLDER_MAP = {
    "RING1":        {"peptide": "RING1", "variant": "shared"},
    "01_RING1wt":   {"peptide": "RING1", "variant": "WT"},
    "02_RING1cit":  {"peptide": "RING1", "variant": "Cit"},
    "03_RYBPwt":    {"peptide": "RYBP",  "variant": "WT"},
    "04_RYBPcit53": {"peptide": "RYBP",  "variant": "Cit53"},
    "05_RYBPcit56": {"peptide": "RYBP",  "variant": "Cit56"},
}

# Tabelle master per la mappatura finestra → residui ChimeraX
# RING1: 14 finestre, residui /A:2-21, ARG12/CIT12 al residuo /A:12
RING1_WINDOWS = {
    1:  {"range": "2-8",   "sequence": "ASP-GLY-ALA-SER-GLU-ILE-GLU",       "arg_pos": None},
    2:  {"range": "3-9",   "sequence": "GLY-ALA-SER-GLU-ILE-GLU-LEU",       "arg_pos": None},
    3:  {"range": "4-10",  "sequence": "ALA-SER-GLU-ILE-GLU-LEU-VAL",       "arg_pos": None},
    4:  {"range": "5-11",  "sequence": "SER-GLU-ILE-GLU-LEU-VAL-PHE",       "arg_pos": None},
    5:  {"range": "6-12",  "sequence": "GLU-ILE-GLU-LEU-VAL-PHE-ARG/CIT",   "arg_pos": 7},
    6:  {"range": "7-13",  "sequence": "ILE-GLU-LEU-VAL-PHE-ARG/CIT-PRO",   "arg_pos": 6},
    7:  {"range": "8-14",  "sequence": "GLU-LEU-VAL-PHE-ARG/CIT-PRO-HIS",   "arg_pos": 5},
    8:  {"range": "9-15",  "sequence": "LEU-VAL-PHE-ARG/CIT-PRO-HIS-PRO",   "arg_pos": 4},
    9:  {"range": "10-16", "sequence": "VAL-PHE-ARG/CIT-PRO-HIS-PRO-THR",   "arg_pos": 3},
    10: {"range": "11-17", "sequence": "PHE-ARG/CIT-PRO-HIS-PRO-THR-LEU",   "arg_pos": 2},
    11: {"range": "12-18", "sequence": "ARG/CIT-PRO-HIS-PRO-THR-LEU-MET",   "arg_pos": 1},
    12: {"range": "13-19", "sequence": "PRO-HIS-PRO-THR-LEU-MET-GLU",       "arg_pos": None},
    13: {"range": "14-20", "sequence": "HIS-PRO-THR-LEU-MET-GLU-LYS",       "arg_pos": None},
    14: {"range": "15-21", "sequence": "PRO-THR-LEU-MET-GLU-LYS-ASP",       "arg_pos": None},
}

# RYBP: 13 finestre, ARG53 (/A:7), ARG56 (/A:10)
RYBP_WINDOWS = {
    1:  {"range": "2-8",   "sequence": "LYS-GLY-THR-SER-THR-ARG53-LYS",                       "arg53_pos": 6,    "arg56_pos": None},
    2:  {"range": "3-9",   "sequence": "GLY-THR-SER-THR-ARG53-LYS-PRO",                       "arg53_pos": 5,    "arg56_pos": None},
    3:  {"range": "4-10",  "sequence": "THR-SER-THR-ARG53-LYS-PRO-ARG56",                     "arg53_pos": 4,    "arg56_pos": 7},
    4:  {"range": "5-11",  "sequence": "SER-THR-ARG53-LYS-PRO-ARG56-ILE",                     "arg53_pos": 3,    "arg56_pos": 6},
    5:  {"range": "6-12",  "sequence": "THR-ARG53-LYS-PRO-ARG56-ILE-ASN",                     "arg53_pos": 2,    "arg56_pos": 5},
    6:  {"range": "7-13",  "sequence": "ARG53-LYS-PRO-ARG56-ILE-ASN-SER",                     "arg53_pos": 1,    "arg56_pos": 4},
    7:  {"range": "8-14",  "sequence": "LYS-PRO-ARG56-ILE-ASN-SER-GLN",                       "arg53_pos": None, "arg56_pos": 3},
    8:  {"range": "9-15",  "sequence": "PRO-ARG56-ILE-ASN-SER-GLN-LEU",                       "arg53_pos": None, "arg56_pos": 2},
    9:  {"range": "10-16", "sequence": "ARG56-ILE-ASN-SER-GLN-LEU-VAL",                        "arg53_pos": None, "arg56_pos": 1},
    10: {"range": "11-17", "sequence": "ILE-ASN-SER-GLN-LEU-VAL-ALA",                          "arg53_pos": None, "arg56_pos": None},
    11: {"range": "12-18", "sequence": "ASN-SER-GLN-LEU-VAL-ALA-GLN",                          "arg53_pos": None, "arg56_pos": None},
    12: {"range": "13-19", "sequence": "SER-GLN-LEU-VAL-ALA-GLN-GLN",                          "arg53_pos": None, "arg56_pos": None},
    13: {"range": "14-20", "sequence": "GLN-LEU-VAL-ALA-GLN-GLN-TYR",                          "arg53_pos": None, "arg56_pos": None},
}



# ==============================================================================
# 1. PARSING DEI FILE .LOG DI AUTODOCK VINA
# ==============================================================================
def parse_vina_log(filepath):
    """
    Parsa un file .log di AutoDock Vina ed estrae tutte le affinità (modi).
    
    Returns:
        list[float]: lista dei valori di affinità di legame (kcal/mol),
                     ordinati dal migliore al peggiore.
    """
    affinities = []
    in_results = False
    
    with open(filepath, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            stripped = line.strip()
            
            # La tabella inizia dopo la riga dei trattini
            if stripped.startswith("-----+"):
                in_results = True
                continue
            
            if in_results and stripped:
                # Formato:  "   1       -8.217          0          0"
                parts = stripped.split()
                if len(parts) >= 2:
                    try:
                        mode_num = int(parts[0])
                        affinity = float(parts[1])
                        affinities.append(affinity)
                    except ValueError:
                        # Fine della tabella
                        in_results = False
            elif in_results and not stripped:
                # Riga vuota = fine tabella
                in_results = False
    
    return affinities


# ==============================================================================
# 2. SCANSIONE DI TUTTE LE CARTELLE
# ==============================================================================
def scan_all_logs(base_dir):
    """
    Scansiona ricorsivamente tutte le cartelle logs/ dentro base_dir.
    
    Returns:
        list[dict]: ogni dict contiene i metadati del file e le affinità parsate.
    """
    results = []
    
    for folder_name, meta in FOLDER_MAP.items():
        logs_dir = os.path.join(base_dir, folder_name, "logs")
        
        if not os.path.isdir(logs_dir):
            print(f"  [ATTENZIONE] Cartella non trovata: {logs_dir}")
            continue
        
        log_files = sorted(glob.glob(os.path.join(logs_dir, "*.log")))
        
        for log_path in log_files:
            filename = os.path.basename(log_path)
            
            # Estrai numero finestra dal nome (es. _w4_ oppure _w12_)
            win_match = re.search(r"_w(\d+)_", filename)
            if not win_match:
                print(f"  [SKIP] Nome file non riconosciuto: {filename}")
                continue
            
            win_num = int(win_match.group(1))
            
            # Estrai tipo recettore (DOMAIN o MONOMER)
            if "DOMAIN" in filename.upper():
                receptor = "DOMAIN"
            elif "MONOMER" in filename.upper():
                receptor = "MONOMER"
            else:
                print(f"  [SKIP] Tipo recettore non trovato: {filename}")
                continue
            
            # Determina la variante effettiva
            # Per i file nella cartella 03_RYBPwt, bisogna distinguere tra file
            # che sono veramente WT e file condivisi (senza Arg)
            variant = meta["variant"]
            
            if folder_name == "03_RYBPwt":
                # I file con prefisso "03_RYBP_" (senza "wt") sono condivisi
                if filename.startswith("03_RYBP_w"):
                    variant = "shared"
                else:
                    variant = "WT"
            
            # Parsa il log
            affinities = parse_vina_log(log_path)
            
            if not affinities:
                print(f"  [ERRORE] Nessuna affinità trovata in: {filename}")
                continue
            
            mode1 = affinities[0]
            top3_mean = round(np.mean(affinities[:3]), 3) if len(affinities) >= 3 else round(np.mean(affinities), 3)
            all_modes = affinities[:10]  # Teniamo fino a 10 modi
            
            results.append({
                "peptide":      meta["peptide"],
                "variant":      variant,
                "folder":       folder_name,
                "window":       win_num,
                "receptor":     receptor,
                "mode1":        mode1,
                "top3_mean":    top3_mean,
                "all_modes":    all_modes,
                "filename":     filename,
                "filepath":     log_path,
            })
    
    return results


# ==============================================================================
# 3. RICOSTRUZIONE DELLE SERIE COMPLETE (MERGE WT + CIT CON FINESTRE CONDIVISE)
# ==============================================================================
def build_complete_series(raw_data):
    """
    Per ogni peptide/recettore, unisce le finestre condivise con quelle specifiche
    per creare la serie completa.
    
    Returns:
        dict: {(peptide, receptor, variant): {win_num: {...data...}}}
    """
    # Organizza i dati grezzi
    organized = {}
    for entry in raw_data:
        key = (entry["peptide"], entry["receptor"], entry["variant"])
        if key not in organized:
            organized[key] = {}
        organized[key][entry["window"]] = entry
    
    # Risultato: serie complete
    complete = {}
    
    # --- RING1 ---
    for receptor in ["DOMAIN", "MONOMER"]:
        shared = organized.get(("RING1", receptor, "shared"), {})
        wt_specific = organized.get(("RING1", receptor, "WT"), {})
        cit_specific = organized.get(("RING1", receptor, "Cit"), {})
        
        all_wins = sorted(set(list(shared.keys()) + list(wt_specific.keys()) + list(cit_specific.keys())))
        
        wt_series = {}
        cit_series = {}
        
        for w in all_wins:
            # WT: specifico se esiste, altrimenti condiviso
            if w in wt_specific:
                wt_series[w] = wt_specific[w].copy()
            elif w in shared:
                wt_series[w] = shared[w].copy()
                wt_series[w]["variant"] = "WT"
            
            # Cit: specifico se esiste, altrimenti condiviso
            if w in cit_specific:
                cit_series[w] = cit_specific[w].copy()
            elif w in shared:
                cit_series[w] = shared[w].copy()
                cit_series[w]["variant"] = "Cit"
        
        complete[("RING1", receptor, "WT")] = wt_series
        complete[("RING1", receptor, "Cit")] = cit_series
    
    # --- RYBP ---
    for receptor in ["DOMAIN", "MONOMER"]:
        wt_specific = organized.get(("RYBP", receptor, "WT"), {})
        shared_rybp = organized.get(("RYBP", receptor, "shared"), {})
        cit53_specific = organized.get(("RYBP", receptor, "Cit53"), {})
        cit56_specific = organized.get(("RYBP", receptor, "Cit56"), {})
        
        # WT = WT-specific + shared
        all_wt_wins = sorted(set(list(wt_specific.keys()) + list(shared_rybp.keys())))
        
        wt_series = {}
        for w in all_wt_wins:
            if w in wt_specific:
                wt_series[w] = wt_specific[w].copy()
            elif w in shared_rybp:
                wt_series[w] = shared_rybp[w].copy()
                wt_series[w]["variant"] = "WT"
        
        # Cit53: specifico + shared (dove non c'è Arg53) + WT (dove non c'è né Cit53-specifico né shared)
        all_cit53_wins = sorted(set(list(cit53_specific.keys()) + list(wt_specific.keys()) + list(shared_rybp.keys())))
        cit53_series = {}
        for w in all_cit53_wins:
            if w in cit53_specific:
                cit53_series[w] = cit53_specific[w].copy()
            elif w in shared_rybp:
                cit53_series[w] = shared_rybp[w].copy()
                cit53_series[w]["variant"] = "Cit53"
            elif w in wt_specific:
                cit53_series[w] = wt_specific[w].copy()
                cit53_series[w]["variant"] = "Cit53"
        
        # Cit56: specifico + shared + WT
        all_cit56_wins = sorted(set(list(cit56_specific.keys()) + list(wt_specific.keys()) + list(shared_rybp.keys())))
        cit56_series = {}
        for w in all_cit56_wins:
            if w in cit56_specific:
                cit56_series[w] = cit56_specific[w].copy()
            elif w in shared_rybp:
                cit56_series[w] = shared_rybp[w].copy()
                cit56_series[w]["variant"] = "Cit56"
            elif w in wt_specific:
                cit56_series[w] = wt_specific[w].copy()
                cit56_series[w]["variant"] = "Cit56"
        
        complete[("RYBP", receptor, "WT")] = wt_series
        complete[("RYBP", receptor, "Cit53")] = cit53_series
        complete[("RYBP", receptor, "Cit56")] = cit56_series
    
    return complete


# ==============================================================================
# 4. GENERAZIONE DEL REPORT DI TESTO
# ==============================================================================
def generate_text_report(complete_series, output_path):
    """
    Genera un report testuale dettagliato con tabelle formattate.
    """
    
    with open(output_path, "w", encoding="utf-8") as f:
        timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        
        f.write("=" * 90 + "\n")
        f.write("  REPORT ENERGETICO COMPLETO — SLIDING WINDOWS AUTODOCK VINA (PADI4)\n")
        f.write(f"  Generato il: {timestamp}\n")
        f.write("=" * 90 + "\n\n")
        
        # =============================================
        # SEZIONE RING1
        # =============================================
        for receptor in ["DOMAIN", "MONOMER"]:
            wt_data = complete_series.get(("RING1", receptor, "WT"), {})
            cit_data = complete_series.get(("RING1", receptor, "Cit"), {})
            
            all_wins = sorted(set(list(wt_data.keys()) + list(cit_data.keys())))
            
            if not all_wins:
                continue
            
            f.write("-" * 90 + "\n")
            f.write(f"  RING1 — {receptor}\n")
            f.write(f"  Sequenza: ASP2-GLY-ALA-SER-GLU-ILE-GLU-LEU-VAL-PHE-ARG12/CIT12-PRO-HIS-PRO-THR-LEU-MET-GLU-LYS-ASP21\n")
            f.write("-" * 90 + "\n\n")
            
            # Tabella completa
            header = f"{'Win':>5}  {'Range':>7}  {'WT Mode1':>10}  {'WT Top3':>10}  {'Cit Mode1':>10}  {'Cit Top3':>10}  {'ΔΔG Mode1':>10}  {'Contiene Arg/Cit':>18}"
            f.write(header + "\n")
            f.write("-" * len(header) + "\n")
            
            for w in all_wins:
                win_info = RING1_WINDOWS.get(w, {})
                rng = win_info.get("range", "?")
                arg_pos = win_info.get("arg_pos", None)
                contains_arg = "SÌ (pos. {})".format(arg_pos) if arg_pos else "NO"
                
                wt_m1 = wt_data[w]["mode1"] if w in wt_data else None
                wt_t3 = wt_data[w]["top3_mean"] if w in wt_data else None
                cit_m1 = cit_data[w]["mode1"] if w in cit_data else None
                cit_t3 = cit_data[w]["top3_mean"] if w in cit_data else None
                
                ddg = (cit_m1 - wt_m1) if (wt_m1 is not None and cit_m1 is not None) else None
                
                # Colonne WT
                if wt_m1 is not None:
                    line_out = f"  w{w:<3}  {rng:>7}  {wt_m1:>10.3f}  {wt_t3:>10.3f}  "
                else:
                    line_out = f"  w{w:<3}  {rng:>7}  {'N/A':>10}  {'N/A':>10}  "
                # Colonne Cit
                if cit_m1 is not None:
                    line_out += f"{cit_m1:>10.3f}  {cit_t3:>10.3f}  "
                else:
                    line_out += f"{'N/A':>10}  {'N/A':>10}  "
                # ΔΔG
                if ddg is not None:
                    line_out += f"{ddg:>+10.3f}  "
                else:
                    line_out += f"{'N/A':>10}  "
                # Contiene Arg/Cit
                line_out += f"{contains_arg:>18}\n"
                f.write(line_out)
            
            f.write("\n")
            
            # Tabella dettagliata con tutte le 10 modes per WT
            f.write(f"  [Dettaglio WT — Tutti i modi (kcal/mol)]\n")
            f.write(f"  {'Win':>5}  " + "  ".join([f"{'Mode'+str(i+1):>8}" for i in range(10)]) + "\n")
            f.write("  " + "-" * 95 + "\n")
            for w in all_wins:
                if w in wt_data:
                    modes = wt_data[w].get("all_modes", [])
                    line = f"  w{w:<3}  "
                    for i in range(10):
                        if i < len(modes):
                            line += f"{modes[i]:>8.3f}  "
                        else:
                            line += f"{'—':>8}  "
                    f.write(line + "\n")
            
            f.write("\n")
            
            # Tabella dettagliata con tutte le 10 modes per Cit
            f.write(f"  [Dettaglio Cit — Tutti i modi (kcal/mol)]\n")
            f.write(f"  {'Win':>5}  " + "  ".join([f"{'Mode'+str(i+1):>8}" for i in range(10)]) + "\n")
            f.write("  " + "-" * 95 + "\n")
            for w in all_wins:
                if w in cit_data:
                    modes = cit_data[w].get("all_modes", [])
                    line = f"  w{w:<3}  "
                    for i in range(10):
                        if i < len(modes):
                            line += f"{modes[i]:>8.3f}  "
                        else:
                            line += f"{'—':>8}  "
                    f.write(line + "\n")
            
            f.write("\n" + "=" * 90 + "\n\n")
        
        # =============================================
        # SEZIONE RYBP
        # =============================================
        for receptor in ["DOMAIN", "MONOMER"]:
            wt_data = complete_series.get(("RYBP", receptor, "WT"), {})
            cit53_data = complete_series.get(("RYBP", receptor, "Cit53"), {})
            cit56_data = complete_series.get(("RYBP", receptor, "Cit56"), {})
            
            all_wins = sorted(set(list(wt_data.keys()) + list(cit53_data.keys()) + list(cit56_data.keys())))
            
            if not all_wins:
                continue
            
            f.write("-" * 90 + "\n")
            f.write(f"  RYBP — {receptor}\n")
            f.write(f"  Sequenza: LYS2-GLY-THR-SER-THR-ARG53(/A:7)-LYS-PRO-ARG56(/A:10)-ILE-ASN-SER-GLN-LEU-VAL-ALA-GLN-GLN-TYR20\n")
            f.write("-" * 90 + "\n\n")
            
            header = (f"{'Win':>5}  {'Range':>7}  "
                      f"{'WT Mode1':>10}  {'WT Top3':>10}  "
                      f"{'C53 Mode1':>10}  {'C53 Top3':>10}  "
                      f"{'C56 Mode1':>10}  {'C56 Top3':>10}  "
                      f"{'Arg53':>6}  {'Arg56':>6}")
            f.write(header + "\n")
            f.write("-" * len(header) + "\n")
            
            for w in all_wins:
                win_info = RYBP_WINDOWS.get(w, {})
                rng = win_info.get("range", "?")
                a53 = win_info.get("arg53_pos", None)
                a56 = win_info.get("arg56_pos", None)
                
                wt_m1 = wt_data[w]["mode1"] if w in wt_data else None
                wt_t3 = wt_data[w]["top3_mean"] if w in wt_data else None
                c53_m1 = cit53_data[w]["mode1"] if w in cit53_data else None
                c53_t3 = cit53_data[w]["top3_mean"] if w in cit53_data else None
                c56_m1 = cit56_data[w]["mode1"] if w in cit56_data else None
                c56_t3 = cit56_data[w]["top3_mean"] if w in cit56_data else None
                
                def fmt_val(v):
                    return f"{v:>10.3f}" if v is not None else f"{'N/A':>10}"
                
                def fmt_pos(p):
                    return f"{'p'+str(p):>6}" if p is not None else f"{'—':>6}"
                
                f.write(f"  w{w:<3}  {rng:>7}  "
                        f"{fmt_val(wt_m1)}  {fmt_val(wt_t3)}  "
                        f"{fmt_val(c53_m1)}  {fmt_val(c53_t3)}  "
                        f"{fmt_val(c56_m1)}  {fmt_val(c56_t3)}  "
                        f"{fmt_pos(a53)}  {fmt_pos(a56)}\n")
            
            f.write("\n")
            
            # Dettaglio tutti i modi per WT
            f.write(f"  [Dettaglio WT — Tutti i modi (kcal/mol)]\n")
            f.write(f"  {'Win':>5}  " + "  ".join([f"{'Mode'+str(i+1):>8}" for i in range(10)]) + "\n")
            f.write("  " + "-" * 95 + "\n")
            for w in all_wins:
                if w in wt_data:
                    modes = wt_data[w].get("all_modes", [])
                    line = f"  w{w:<3}  "
                    for i in range(10):
                        if i < len(modes):
                            line += f"{modes[i]:>8.3f}  "
                        else:
                            line += f"{'—':>8}  "
                    f.write(line + "\n")
            
            f.write("\n")
            
            # Dettaglio Cit53
            f.write(f"  [Dettaglio Cit53 — Tutti i modi (kcal/mol)]\n")
            f.write(f"  {'Win':>5}  " + "  ".join([f"{'Mode'+str(i+1):>8}" for i in range(10)]) + "\n")
            f.write("  " + "-" * 95 + "\n")
            for w in all_wins:
                if w in cit53_data:
                    modes = cit53_data[w].get("all_modes", [])
                    line = f"  w{w:<3}  "
                    for i in range(10):
                        if i < len(modes):
                            line += f"{modes[i]:>8.3f}  "
                        else:
                            line += f"{'—':>8}  "
                    f.write(line + "\n")
            
            f.write("\n")
            
            # Dettaglio Cit56
            f.write(f"  [Dettaglio Cit56 — Tutti i modi (kcal/mol)]\n")
            f.write(f"  {'Win':>5}  " + "  ".join([f"{'Mode'+str(i+1):>8}" for i in range(10)]) + "\n")
            f.write("  " + "-" * 95 + "\n")
            for w in all_wins:
                if w in cit56_data:
                    modes = cit56_data[w].get("all_modes", [])
                    line = f"  w{w:<3}  "
                    for i in range(10):
                        if i < len(modes):
                            line += f"{modes[i]:>8.3f}  "
                        else:
                            line += f"{'—':>8}  "
                    f.write(line + "\n")
            
            f.write("\n" + "=" * 90 + "\n\n")
    
    print(f"  ✓ Report di testo salvato: {output_path}")


# ==============================================================================
# 5. GENERAZIONE DEL CSV
# ==============================================================================
def generate_csv(complete_series, output_path):
    """
    Genera un CSV master con tutti i dati.
    """
    with open(output_path, "w", encoding="utf-8") as f:
        # Header
        f.write("Peptide,Receptor,Variant,Window,Window_Num,Range,Mode1_dG,Mode2_dG,Mode3_dG,Top3_Mean_dG,Contains_Arg_Cit,Arg_Position,Filename\n")
        
        for (peptide, receptor, variant), series in sorted(complete_series.items()):
            for w in sorted(series.keys()):
                entry = series[w]
                modes = entry.get("all_modes", [])
                
                # Determina se contiene Arg/Cit
                if peptide == "RING1":
                    win_info = RING1_WINDOWS.get(w, {})
                    contains = "Yes" if win_info.get("arg_pos") else "No"
                    arg_pos = win_info.get("arg_pos", "")
                else:
                    win_info = RYBP_WINDOWS.get(w, {})
                    if variant == "Cit53":
                        contains = "Yes" if win_info.get("arg53_pos") else "No"
                        arg_pos = win_info.get("arg53_pos", "")
                    elif variant == "Cit56":
                        contains = "Yes" if win_info.get("arg56_pos") else "No"
                        arg_pos = win_info.get("arg56_pos", "")
                    else:
                        has53 = win_info.get("arg53_pos") is not None
                        has56 = win_info.get("arg56_pos") is not None
                        contains = "Yes" if (has53 or has56) else "No"
                        positions = []
                        if has53:
                            positions.append(f"R53@p{win_info['arg53_pos']}")
                        if has56:
                            positions.append(f"R56@p{win_info['arg56_pos']}")
                        arg_pos = "+".join(positions) if positions else ""
                
                rng = win_info.get("range", "")
                m1 = modes[0] if len(modes) > 0 else ""
                m2 = modes[1] if len(modes) > 1 else ""
                m3 = modes[2] if len(modes) > 2 else ""
                t3 = entry.get("top3_mean", "")
                fname = entry.get("filename", "")
                
                f.write(f"{peptide},{receptor},{variant},w{w},{w},{rng},{m1},{m2},{m3},{t3},{contains},{arg_pos},{fname}\n")
    
    print(f"  ✓ File CSV salvato: {output_path}")


# ==============================================================================
# 6. GENERAZIONE GRAFICI AD ALTA RISOLUZIONE
# ==============================================================================

def _style_energy_ax(ax, all_wins, title, show_xlabel=True):
    """Applica stile comune agli assi dei profili energetici."""
    ax.set_facecolor("#F5F7FA")
    ax.set_ylabel(r"Binding Affinity $\Delta G$ (kcal/mol)", fontsize=13,
                  fontweight="bold", color="#1E293B")
    ax.set_title(title, fontsize=15, fontweight="bold", color="#0F172A", pad=15)
    ax.set_xticks(all_wins)
    ax.set_xticklabels([f"w{w}" for w in all_wins], fontsize=10, fontweight="medium")
    if show_xlabel:
        ax.set_xlabel("Sliding Window", fontsize=13, fontweight="bold", color="#1E293B")
    ax.tick_params(axis="y", labelsize=10)
    ax.grid(True, linestyle=":", alpha=0.5, color="#94A3B8")


def _style_ddg_ax(ax, all_wins, ylabel):
    """Applica stile comune agli assi ΔΔG."""
    ax.set_facecolor("#F5F7FA")
    ax.set_xlabel("Sliding Window", fontsize=13, fontweight="bold", color="#1E293B")
    ax.set_ylabel(ylabel, fontsize=12, fontweight="bold", color="#1E293B")
    ax.set_xticks(all_wins)
    ax.set_xticklabels([f"w{w}" for w in all_wins], fontsize=10, fontweight="medium")
    ax.tick_params(axis="y", labelsize=10)
    ax.grid(True, axis="y", linestyle=":", alpha=0.4, color="#94A3B8")
    ax.axhline(0, color="#475569", linewidth=1.2, linestyle="-")
    ax.text(0.01, 0.95, "Green = Cit more stable  |  Red = WT more stable",
            transform=ax.transAxes, fontsize=8.5, color="#64748B",
            verticalalignment="top")


def _annotate_minimum(ax, x_vals, y_vals, variant_label):
    """Annota il minimo energetico globale su un asse."""
    if not x_vals or not y_vals:
        return
    min_idx = int(np.argmin(y_vals))
    min_x = x_vals[min_idx]
    min_y = y_vals[min_idx]
    ax.annotate(f"Min: {min_y:.3f}\n({variant_label}, w{min_x})",
                xy=(min_x, min_y),
                xytext=(min_x + 1.5, min_y + 0.3),
                fontsize=9, fontweight="bold", color="#1E293B",
                arrowprops=dict(arrowstyle="->", color="#64748B", lw=1.5),
                bbox=dict(boxstyle="round,pad=0.4", facecolor="white",
                          edgecolor="#CBD5E1", alpha=0.95),
                zorder=10)


# ── RING1 ────────────────────────────────────────────────────────────────────

def plot_ring1_profiles(complete_series, base_dir):
    """
    RING1: two separate images per receptor (DOMAIN / MONOMER).
      1) Energy profile (WT vs Cit)
      2) ΔΔG bar chart (Cit − WT)
    """

    for receptor in ["DOMAIN", "MONOMER"]:
        wt_data = complete_series.get(("RING1", receptor, "WT"), {})
        cit_data = complete_series.get(("RING1", receptor, "Cit"), {})

        if not wt_data and not cit_data:
            continue

        all_wins = sorted(set(list(wt_data.keys()) + list(cit_data.keys())))
        wt_wins = sorted(wt_data.keys())
        cit_wins = sorted(cit_data.keys())

        wt_mode1 = [wt_data[w]["mode1"] for w in wt_wins]
        wt_top3  = [wt_data[w]["top3_mean"] for w in wt_wins]
        cit_mode1 = [cit_data[w]["mode1"] for w in cit_wins]
        cit_top3  = [cit_data[w]["top3_mean"] for w in cit_wins]

        arg_region = [w for w in all_wins
                      if RING1_WINDOWS.get(w, {}).get("arg_pos") is not None]

        # ═══════════════════════════════════════════════════════════════
        # FIGURE 1 — Energy Profile
        # ═══════════════════════════════════════════════════════════════
        fig1, ax1 = plt.subplots(figsize=(14, 7), dpi=200)
        fig1.patch.set_facecolor("#FAFBFD")

        # Arg/Cit region band
        if arg_region:
            ax1.axvspan(min(arg_region) - 0.4, max(arg_region) + 0.4,
                        alpha=0.12, color="#FF6B6B", zorder=0,
                        label="Arg/Cit Region")

        # WT
        ax1.plot(wt_wins, wt_mode1, color="#2563EB", linewidth=2.5, marker="o",
                 markersize=9, markeredgecolor="white", markeredgewidth=1.5,
                 label="WT — Mode 1", zorder=5,
                 path_effects=[pe.Stroke(linewidth=4, foreground="white"), pe.Normal()])
        ax1.plot(wt_wins, wt_top3, color="#2563EB", linewidth=1.8, linestyle="--",
                 marker="o", markersize=5, alpha=0.55,
                 label="WT — Top 3 Mean", zorder=4)

        # Cit
        ax1.plot(cit_wins, cit_mode1, color="#DC2626", linewidth=2.5, marker="s",
                 markersize=9, markeredgecolor="white", markeredgewidth=1.5,
                 label="Cit — Mode 1", zorder=5,
                 path_effects=[pe.Stroke(linewidth=4, foreground="white"), pe.Normal()])
        ax1.plot(cit_wins, cit_top3, color="#DC2626", linewidth=1.8, linestyle="--",
                 marker="s", markersize=5, alpha=0.55,
                 label="Cit — Top 3 Mean", zorder=4)

        # Global minimum annotation
        all_m1 = (list(zip(wt_wins, wt_mode1, ["WT"]*len(wt_wins))) +
                  list(zip(cit_wins, cit_mode1, ["Cit"]*len(cit_wins))))
        best = min(all_m1, key=lambda t: t[1])
        _annotate_minimum(ax1, [best[0]], [best[1]], best[2])

        _style_energy_ax(ax1, all_wins,
                         f"Sliding Window Energy Profile — RING1 on PADI4 ({receptor})")
        ax1.legend(loc="upper right", fontsize=9.5, framealpha=0.95,
                   edgecolor="#CBD5E1", fancybox=True)

        plt.tight_layout()
        out1 = os.path.join(base_dir, f"RING1_{receptor}_energy_profile.png")
        plt.savefig(out1, bbox_inches="tight", facecolor=fig1.get_facecolor())
        plt.close()
        print(f"  ✓ Plot saved: {out1}")

        # ═══════════════════════════════════════════════════════════════
        # FIGURE 2 — ΔΔG (Cit − WT)
        # ═══════════════════════════════════════════════════════════════
        fig2, ax2 = plt.subplots(figsize=(14, 5), dpi=200)
        fig2.patch.set_facecolor("#FAFBFD")

        common_wins = sorted(set(wt_wins) & set(cit_wins))
        ddg_vals = [cit_data[w]["mode1"] - wt_data[w]["mode1"] for w in common_wins]
        bar_colors = ["#22C55E" if v < 0 else "#EF4444" for v in ddg_vals]
        ax2.bar(common_wins, ddg_vals, color=bar_colors, alpha=0.85,
                edgecolor="white", linewidth=0.8, width=0.7)

        # Value labels on bars
        for xw, dv in zip(common_wins, ddg_vals):
            ax2.text(xw, dv + (0.02 if dv >= 0 else -0.02), f"{dv:+.2f}",
                     ha="center", va="bottom" if dv >= 0 else "top",
                     fontsize=8, fontweight="bold", color="#334155")

        if arg_region:
            ax2.axvspan(min(arg_region) - 0.4, max(arg_region) + 0.4,
                        alpha=0.08, color="#FF6B6B", zorder=0)

        _style_ddg_ax(ax2, all_wins,
                      r"$\Delta\Delta G_{\mathrm{bind}}$ (Cit $-$ WT)  [kcal/mol]")
        ax2.set_title(f"Binding Affinity Difference — RING1 on PADI4 ({receptor})",
                      fontsize=14, fontweight="bold", color="#0F172A", pad=12)

        plt.tight_layout()
        out2 = os.path.join(base_dir, f"RING1_{receptor}_ddG_comparison.png")
        plt.savefig(out2, bbox_inches="tight", facecolor=fig2.get_facecolor())
        plt.close()
        print(f"  ✓ Plot saved: {out2}")


# ── RYBP — helper per un singolo confronto WT vs CitX ────────────────────────

def _plot_rybp_pair(complete_series, base_dir, receptor,
                    cit_key, cit_label, cit_color, cit_marker,
                    arg_field, arg_band_color, tag):
    """
    Genera due immagini (profile + ΔΔG) per un singolo confronto WT vs CitX.

    Parameters
    ----------
    cit_key     : chiave variante nel dict, es. "Cit53"
    cit_label   : etichetta nei grafici, es. "Cit53"
    cit_color   : colore principale per la variante
    cit_marker  : marcatore per la variante
    arg_field   : campo in RYBP_WINDOWS per trovare la posizione, es. "arg53_pos"
    arg_band_color : colore della banda evidenziata
    tag         : suffisso per i nomi file, es. "RYBP53"
    """
    wt_data  = complete_series.get(("RYBP", receptor, "WT"), {})
    cit_data = complete_series.get(("RYBP", receptor, cit_key), {})

    if not wt_data and not cit_data:
        return

    all_wins  = sorted(set(list(wt_data.keys()) + list(cit_data.keys())))
    wt_wins   = sorted(wt_data.keys())
    cit_wins  = sorted(cit_data.keys())

    wt_mode1  = [wt_data[w]["mode1"] for w in wt_wins]
    wt_top3   = [wt_data[w]["top3_mean"] for w in wt_wins]
    cit_mode1 = [cit_data[w]["mode1"] for w in cit_wins]
    cit_top3  = [cit_data[w]["top3_mean"] for w in cit_wins]

    arg_region = [w for w in all_wins
                  if RYBP_WINDOWS.get(w, {}).get(arg_field) is not None]

    # ═══════════════════════════════════════════════════════════════
    # FIGURE 1 — Energy Profile
    # ═══════════════════════════════════════════════════════════════
    fig1, ax1 = plt.subplots(figsize=(14, 7), dpi=200)
    fig1.patch.set_facecolor("#FAFBFD")

    if arg_region:
        ax1.axvspan(min(arg_region) - 0.35, max(arg_region) + 0.35,
                    alpha=0.12, color=arg_band_color, zorder=0,
                    label=f"Arg{tag[-2:]}/Cit{tag[-2:]} Region")

    # WT
    ax1.plot(wt_wins, wt_mode1, color="#2563EB", linewidth=2.5, marker="o",
             markersize=9, markeredgecolor="white", markeredgewidth=1.5,
             label="WT — Mode 1", zorder=5,
             path_effects=[pe.Stroke(linewidth=4, foreground="white"), pe.Normal()])
    ax1.plot(wt_wins, wt_top3, color="#2563EB", linewidth=1.8, linestyle="--",
             marker="o", markersize=5, alpha=0.55,
             label="WT — Top 3 Mean", zorder=4)

    # Cit
    ax1.plot(cit_wins, cit_mode1, color=cit_color, linewidth=2.5, marker=cit_marker,
             markersize=9, markeredgecolor="white", markeredgewidth=1.5,
             label=f"{cit_label} — Mode 1", zorder=5,
             path_effects=[pe.Stroke(linewidth=4, foreground="white"), pe.Normal()])
    ax1.plot(cit_wins, cit_top3, color=cit_color, linewidth=1.8, linestyle="--",
             marker=cit_marker, markersize=5, alpha=0.55,
             label=f"{cit_label} — Top 3 Mean", zorder=4)

    # Global minimum
    all_m1 = (list(zip(wt_wins, wt_mode1, ["WT"]*len(wt_wins))) +
              list(zip(cit_wins, cit_mode1, [cit_label]*len(cit_wins))))
    best = min(all_m1, key=lambda t: t[1])
    _annotate_minimum(ax1, [best[0]], [best[1]], best[2])

    _style_energy_ax(ax1, all_wins,
                     f"Sliding Window Energy Profile — RYBP (WT vs {cit_label}) on PADI4 ({receptor})")
    ax1.legend(loc="upper right", fontsize=9.5, framealpha=0.95,
               edgecolor="#CBD5E1", fancybox=True)

    plt.tight_layout()
    out1 = os.path.join(base_dir, f"{tag}_{receptor}_energy_profile.png")
    plt.savefig(out1, bbox_inches="tight", facecolor=fig1.get_facecolor())
    plt.close()
    print(f"  ✓ Plot saved: {out1}")

    # ═══════════════════════════════════════════════════════════════
    # FIGURE 2 — ΔΔG (Cit − WT)
    # ═══════════════════════════════════════════════════════════════
    fig2, ax2 = plt.subplots(figsize=(14, 5), dpi=200)
    fig2.patch.set_facecolor("#FAFBFD")

    common_wins = sorted(set(wt_wins) & set(cit_wins))
    ddg_vals = [cit_data[w]["mode1"] - wt_data[w]["mode1"] for w in common_wins]
    bar_colors = ["#22C55E" if v < 0 else "#EF4444" for v in ddg_vals]
    ax2.bar(common_wins, ddg_vals, color=bar_colors, alpha=0.85,
            edgecolor="white", linewidth=0.8, width=0.7)

    for xw, dv in zip(common_wins, ddg_vals):
        ax2.text(xw, dv + (0.02 if dv >= 0 else -0.02), f"{dv:+.2f}",
                 ha="center", va="bottom" if dv >= 0 else "top",
                 fontsize=8, fontweight="bold", color="#334155")

    if arg_region:
        ax2.axvspan(min(arg_region) - 0.35, max(arg_region) + 0.35,
                    alpha=0.08, color=arg_band_color, zorder=0)

    _style_ddg_ax(ax2, all_wins,
                  rf"$\Delta\Delta G_{{\mathrm{{bind}}}}$ ({cit_label} $-$ WT)  [kcal/mol]")
    ax2.set_title(f"Binding Affinity Difference — RYBP (WT vs {cit_label}) on PADI4 ({receptor})",
                  fontsize=14, fontweight="bold", color="#0F172A", pad=12)

    plt.tight_layout()
    out2 = os.path.join(base_dir, f"{tag}_{receptor}_ddG_comparison.png")
    plt.savefig(out2, bbox_inches="tight", facecolor=fig2.get_facecolor())
    plt.close()
    print(f"  ✓ Plot saved: {out2}")


def plot_rybp_profiles(complete_series, base_dir):
    """
    RYBP: four separate images per receptor (DOMAIN / MONOMER).
      - RYBP53: WT vs Cit53 (energy profile + ΔΔG)
      - RYBP56: WT vs Cit56 (energy profile + ΔΔG)
    """
    for receptor in ["DOMAIN", "MONOMER"]:
        # --- Arg53 / Cit53 ---
        _plot_rybp_pair(
            complete_series, base_dir, receptor,
            cit_key="Cit53", cit_label="Cit53",
            cit_color="#EA580C", cit_marker="^",
            arg_field="arg53_pos", arg_band_color="#F97316",
            tag="RYBP53",
        )
        # --- Arg56 / Cit56 ---
        _plot_rybp_pair(
            complete_series, base_dir, receptor,
            cit_key="Cit56", cit_label="Cit56",
            cit_color="#16A34A", cit_marker="D",
            arg_field="arg56_pos", arg_band_color="#22C55E",
            tag="RYBP56",
        )


# ==============================================================================
# MAIN
# ==============================================================================
if __name__ == "__main__":
    print()
    print("=" * 70)
    print("  ANALISI ENERGETICA SLIDING WINDOWS — AUTODOCK VINA / PADI4")
    print("=" * 70)
    print()
    
    # 1. Scansione dei file di log
    print("[1/4] Scansione dei file .log...")
    raw_data = scan_all_logs(BASE_DIR)
    print(f"      Trovati {len(raw_data)} file .log validi.")
    print()
    
    if not raw_data:
        print("  ✗ ERRORE: Nessun dato estratto! Controlla la struttura delle cartelle.")
        sys.exit(1)
    
    # 2. Ricostruzione serie complete
    print("[2/4] Ricostruzione delle serie complete (merge condivise + specifiche)...")
    complete = build_complete_series(raw_data)
    
    total_entries = sum(len(v) for v in complete.values())
    print(f"      Serie ricostruite: {len(complete)} | Totale data point: {total_entries}")
    print()
    
    # 3. Generazione report
    print("[3/4] Generazione dei report (testo + CSV)...")
    generate_text_report(complete, OUTPUT_TXT)
    generate_csv(complete, OUTPUT_CSV)
    print()
    
    # 4. Generazione grafici
    print("[4/4] Generazione dei grafici comparativi...")
    plot_ring1_profiles(complete, BASE_DIR)
    plot_rybp_profiles(complete, BASE_DIR)
    
    print()
    print("=" * 70)
    print("  ✓ PIPELINE COMPLETATA CON SUCCESSO!")
    print("=" * 70)
    print()
    print(f"  Output generati in: {BASE_DIR}")
    print(f"    • {os.path.basename(OUTPUT_TXT)}")
    print(f"    • {os.path.basename(OUTPUT_CSV)}")
    print()
    print("  Plots — RING1:")
    print("    • RING1_DOMAIN_energy_profile.png")
    print("    • RING1_DOMAIN_ddG_comparison.png")
    print("    • RING1_MONOMER_energy_profile.png")
    print("    • RING1_MONOMER_ddG_comparison.png")
    print()
    print("  Plots — RYBP (Arg53/Cit53):")
    print("    • RYBP53_DOMAIN_energy_profile.png")
    print("    • RYBP53_DOMAIN_ddG_comparison.png")
    print("    • RYBP53_MONOMER_energy_profile.png")
    print("    • RYBP53_MONOMER_ddG_comparison.png")
    print()
    print("  Plots — RYBP (Arg56/Cit56):")
    print("    • RYBP56_DOMAIN_energy_profile.png")
    print("    • RYBP56_DOMAIN_ddG_comparison.png")
    print("    • RYBP56_MONOMER_energy_profile.png")
    print("    • RYBP56_MONOMER_ddG_comparison.png")
    print()
