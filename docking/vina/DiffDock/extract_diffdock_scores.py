#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Script per l'estrazione dei 5 migliori punteggi (confidence scores) di DiffDock
dalla cartella 'best', suddivisi per Dominio e Monomero, con calcolo di medie
e deviazioni standard.

Autore: Antigravity
Data: 2026-08-15
"""

import os
import re
import math
import statistics
import argparse
from pathlib import Path
from collections import defaultdict
from datetime import datetime

# Regex per estrarre informazioni dai nomi dei file SDF in 'best'
# Es: 01_RING1wt_shortby3_50runs_DOMAIN_2.406_run_49.sdf
FILENAME_PATTERN = re.compile(
    r"^(?P<pep>\d+_[A-Za-z0-9]+)_.*?(?P<mode>DOMAIN|MONOMER)_(?P<score>[0-9\.]+)(?:_run_(?P<run>\d+))?\.sdf$",
    re.IGNORECASE,
)


def parse_best_folder(folder_path: Path):
    """
    Legge tutti i file .sdf all'interno della cartella specificata e li raggruppa
    per modalità (DOMAIN / MONOMER) e peptide.
    """
    if not folder_path.exists() or not folder_path.is_dir():
        raise FileNotFoundError(f"Cartella non trovata: {folder_path.resolve()}")

    data = defaultdict(lambda: defaultdict(list))
    unmatched_files = []
    total_files = 0

    for file_path in sorted(folder_path.iterdir()):
        if file_path.suffix.lower() != ".sdf":
            continue
        
        total_files += 1
        filename = file_path.name
        match = FILENAME_PATTERN.match(filename)

        if match:
            pep = match.group("pep")
            mode = match.group("mode").upper()
            score = float(match.group("score"))
            run = int(match.group("run")) if match.group("run") else None

            data[mode][pep].append({
                "score": score,
                "run": run,
                "filename": filename,
                "filepath": file_path,
            })
        else:
            unmatched_files.append(filename)

    return data, total_files, unmatched_files


def calculate_stats(scores: list[float]):
    """
    Calcola statistiche descrittive su una lista di punteggi:
    - Conteggio N
    - Media
    - Deviazione standard campionaria (s, ddof=1)
    - Deviazione standard della popolazione (sigma, ddof=0)
    - Minimo e Massimo
    """
    n = len(scores)
    if n == 0:
        return {
            "n": 0,
            "mean": None,
            "stdev_sample": None,
            "stdev_pop": None,
            "min": None,
            "max": None,
        }

    mean_val = statistics.mean(scores)
    min_val = min(scores)
    max_val = max(scores)

    if n > 1:
        stdev_s = statistics.stdev(scores)  # ddof = 1
        stdev_p = statistics.pstdev(scores) # ddof = 0
    else:
        stdev_s = float("nan")
        stdev_p = 0.0

    return {
        "n": n,
        "mean": mean_val,
        "stdev_sample": stdev_s,
        "stdev_pop": stdev_p,
        "min": min_val,
        "max": max_val,
    }


def generate_report(data: dict, total_files: int, unmatched: list[str], top_n: int = 5, ascending: bool = True) -> str:
    """
    Genera il testo completo del report con formattazione dettagliata e tabelle.
    """
    lines = []
    sep_double = "=" * 85
    sep_single = "-" * 85

    now_str = datetime.now().strftime("%Y-%m-%d %H:%M:%S")

    lines.append(sep_double)
    lines.append("  REPORT ESTRAZIONE TOP SCORES DIFFDOCK E ANALISI STATISTICA")
    lines.append(sep_double)
    lines.append(f"Data generazione : {now_str}")
    lines.append(f"File SDF analizzati: {total_files}")
    lines.append(f"Criterio selezione : Top {top_n} ({'Punteggio più basso = Migliore' if ascending else 'Punteggio più alto = Migliore'})")
    lines.append(f"Convenzione Dev.Std: Deviazione standard campionaria (s, N-1)")
    lines.append(sep_double)
    lines.append("")

    if unmatched:
        lines.append(f"[ATTENZIONE] {len(unmatched)} file non hanno rispettato il pattern standard:")
        for uf in unmatched:
            lines.append(f"  - {uf}")
        lines.append("")

    modes = ["DOMAIN", "MONOMER"]
    mode_labels = {
        "DOMAIN": "DOMINIO (DOMAIN)",
        "MONOMER": "MONOMERO (MONOMER)",
    }

    summary_stats = defaultdict(dict)

    for mode in modes:
        mode_label = mode_labels.get(mode, mode)
        lines.append(sep_double)
        lines.append(f"  SEZIONE: {mode_label}")
        lines.append(sep_double)
        lines.append("")

        peptides = sorted(data[mode].keys())
        if not peptides:
            lines.append("Nessun dato disponibile per questa categoria.\n")
            continue

        for pep in peptides:
            all_entries = data[mode][pep]
            # Ordinamento: se ascending=True, valori più bassi per primi
            sorted_entries = sorted(all_entries, key=lambda x: x["score"], reverse=not ascending)
            top_entries = sorted_entries[:top_n]
            top_scores = [x["score"] for x in top_entries]

            stats = calculate_stats(top_scores)
            summary_stats[mode][pep] = {
                "stats": stats,
                "scores": top_scores,
                "total_available": len(all_entries),
            }

            lines.append(f"Peptide: {pep}")
            lines.append(f"  Totale pose disponibili: {len(all_entries)} | Pose considerate nella Top {top_n}: {len(top_entries)}")
            lines.append(f"  Dettaglio Top {top_n} pose:")
            for rank, entry in enumerate(top_entries, 1):
                run_info = f"Run {entry['run']:02d}" if entry['run'] is not None else "Run N/A"
                lines.append(f"    [{rank}] Score: {entry['score']:7.3f}  |  {run_info:6s}  |  File: {entry['filename']}")

            stdev_s_str = f"{stats['stdev_sample']:.4f}" if not math.isnan(stats['stdev_sample']) else "N/A (N=1)"
            stdev_p_str = f"{stats['stdev_pop']:.4f}"
            lines.append("  Statistiche sui Top Scores:")
            lines.append(f"    -> Media (Mean)              : {stats['mean']:.4f}")
            lines.append(f"    -> Dev. Standard Campionaria : {stdev_s_str}")
            lines.append(f"    -> Dev. Standard Popolazione : {stdev_p_str}")
            lines.append(f"    -> Min: {stats['min']:.3f}  |  Max: {stats['max']:.3f}")
            lines.append(sep_single)

        # Tabella riassuntiva per la modalità corrente
        lines.append("")
        lines.append(f"TABELLA RIASSUNTIVA - {mode_label}")
        lines.append(sep_single)
        header = f"{'Peptide':<16} | {'N':<3} | {'Scores Estratti':<30} | {'Media':<8} | {'Dev.Std (s)':<11}"
        lines.append(header)
        lines.append(sep_single)

        for pep in peptides:
            p_info = summary_stats[mode][pep]
            stats = p_info["stats"]
            scores_str = ", ".join(f"{s:.3f}" for s in p_info["scores"])
            std_str = f"{stats['stdev_sample']:.4f}" if not math.isnan(stats['stdev_sample']) else "N/A"
            mean_str = f"{stats['mean']:.4f}" if stats['mean'] is not None else "N/A"
            lines.append(f"{pep:<16} | {stats['n']:<3} | {scores_str:<30} | {mean_str:<8} | {std_str:<11}")

        lines.append(sep_single)
        lines.append("\n")

    # Confronto Globale: Dominio vs Monomero
    lines.append(sep_double)
    lines.append("  CONFRONTO DIRETTO: DOMINIO vs MONOMERO")
    lines.append(sep_double)
    lines.append(f"{'Peptide':<16} | {'Dominio (Media +/- Std)':<26} | {'Monomero (Media +/- Std)':<26} | {'Delta Media (Dom-Mon)':<22}")
    lines.append(sep_single)

    all_peps = sorted(set(list(data["DOMAIN"].keys()) + list(data["MONOMER"].keys())))
    for pep in all_peps:
        dom_info = summary_stats["DOMAIN"].get(pep)
        mon_info = summary_stats["MONOMER"].get(pep)

        if dom_info and dom_info["stats"]["mean"] is not None:
            dom_mean = dom_info["stats"]["mean"]
            dom_std = dom_info["stats"]["stdev_sample"]
            dom_std_s = f"{dom_std:.4f}" if not math.isnan(dom_std) else "N/A"
            dom_str = f"{dom_mean:.4f} +/- {dom_std_s}"
        else:
            dom_mean = None
            dom_str = "N/A"

        if mon_info and mon_info["stats"]["mean"] is not None:
            mon_mean = mon_info["stats"]["mean"]
            mon_std = mon_info["stats"]["stdev_sample"]
            mon_std_s = f"{mon_std:.4f}" if not math.isnan(mon_std) else "N/A"
            mon_str = f"{mon_mean:.4f} +/- {mon_std_s}"
        else:
            mon_mean = None
            mon_str = "N/A"

        if dom_mean is not None and mon_mean is not None:
            delta = dom_mean - mon_mean
            delta_str = f"{delta:+.4f}"
        else:
            delta_str = "N/A"

        lines.append(f"{pep:<16} | {dom_str:<26} | {mon_str:<26} | {delta_str:<22}")

    lines.append(sep_single)
    lines.append("\n" + sep_double)
    lines.append("  FINE DEL REPORT")
    lines.append(sep_double + "\n")

    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(
        description="Estrae i migliori score DiffDock dalla cartella best e calcola statistiche (Media e Deviazione Standard)."
    )
    parser.add_argument(
        "-i", "--input-dir",
        type=Path,
        default=Path("best"),
        help="Percorso della cartella contenente i file SDF (default: 'best')",
    )
    parser.add_argument(
        "-o", "--output-file",
        type=Path,
        default=Path("diffdock_top5_scores.txt"),
        help="Nome del file di testo di output (default: 'diffdock_top5_scores.txt')",
    )
    parser.add_argument(
        "-n", "--top-n",
        type=int,
        default=5,
        help="Numero di migliori pose da considerare per ciascun peptide (default: 5)",
    )
    parser.add_argument(
        "--highest-first",
        action="store_true",
        help="Se specificato, considera i valori più alti come migliori (default: valori più bassi = migliori)",
    )

    args = parser.parse_args()

    # Risoluzione percorsi relativi alla posizione dello script o alla CWD
    input_dir = args.input_dir
    if not input_dir.is_absolute() and not input_dir.exists():
        script_dir = Path(__file__).resolve().parent
        potential_path = script_dir / input_dir
        if potential_path.exists():
            input_dir = potential_path

    print(f"[INFO] Lettura file da: {input_dir.resolve()}")
    data, total_files, unmatched = parse_best_folder(input_dir)

    ascending = not args.highest_first
    report_text = generate_report(
        data=data,
        total_files=total_files,
        unmatched=unmatched,
        top_n=args.top_n,
        ascending=ascending,
    )

    output_path = args.output_file
    with open(output_path, "w", encoding="utf-8") as f:
        f.write(report_text)

    print(f"[SUCCESSO] Report salvato con successo in: {output_path.resolve()}")
    print("\n" + report_text)


if __name__ == "__main__":
    main()
