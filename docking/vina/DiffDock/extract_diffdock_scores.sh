#!/usr/bin/env bash
# ==============================================================================
# Script: extract_diffdock_scores.sh
# Descrizione: Estrae i migliori 5 score di DiffDock per ciascun peptide
#              dalla cartella 'best', separando per Dominio e Monomero,
#              e calcola Media e Deviazione Standard (campionaria, N-1).
# Uso: ./extract_diffdock_scores.sh [CARTELLA_BEST] [FILE_OUTPUT] [TOP_N]
# Default: CARTELLA_BEST="best", FILE_OUTPUT="diffdock_top5_scores.txt", TOP_N=5
# ==============================================================================

set -euo pipefail

INPUT_DIR="${1:-best}"
OUTPUT_FILE="${2:-diffdock_top5_scores.txt}"
TOP_N="${3:-5}"

# Verifica esistenza della cartella di input
if [ ! -d "$INPUT_DIR" ]; then
    # Prova percorso relativo allo script se eseguito da un'altra cartella
    SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
    if [ -d "${SCRIPT_DIR}/${INPUT_DIR}" ]; then
        INPUT_DIR="${SCRIPT_DIR}/${INPUT_DIR}"
    else
        echo "ERRORE: Cartella non trovata: $INPUT_DIR" >&2
        exit 1
    fi
fi

# Parsing e calcolo statistico tramite awk
awk -v input_dir="$INPUT_DIR" -v top_n="$TOP_N" -v output_file="$OUTPUT_FILE" '
BEGIN {
    # Lettura dei file SDF nella directory
    cmd = "ls -1 \"" input_dir "\"/*.sdf 2>/dev/null"
    total_files = 0

    while ((cmd | getline filepath) > 0) {
        # Estrai solo il nome del file
        n = split(filepath, parts, "/")
        filename = parts[n]
        # In caso di separatori Windows backslash
        n2 = split(filename, parts2, "\\\\")
        filename = parts2[n2]

        # Pattern: (01_RING1wt)...(DOMAIN|MONOMER)_(score)_run_(run).sdf
        # Esempio: 01_RING1wt_shortby3_50runs_DOMAIN_2.406_run_49.sdf
        if (match(filename, /^([0-9]+_[A-Za-z0-9]+)_.*_(DOMAIN|MONOMER)_([0-9\.]+)_run_([0-9]+)\.sdf$/, arr)) {
            pep = arr[1]
            mode = toupper(arr[2])
            score = arr[3] + 0.0
            run = arr[4] + 0

            total_files++
            modes[mode] = 1
            peptides[pep] = 1

            count_pm[mode, pep]++
            idx = count_pm[mode, pep]
            scores_pm[mode, pep, idx] = score
            runs_pm[mode, pep, idx] = run
            files_pm[mode, pep, idx] = filename
        } else {
            unmatched[unmatched_count++] = filename
        }
    }
    close(cmd)

    # Ordinamento peptidi in un array indicizzato
    num_peps = 0
    for (p in peptides) {
        pep_list[num_peps++] = p
    }
    # Ordinamento alfabetico semplice
    for (i = 0; i < num_peps - 1; i++) {
        for (j = i + 1; j < num_peps; j++) {
            if (pep_list[i] > pep_list[j]) {
                tmp = pep_list[i]
                pep_list[i] = pep_list[j]
                pep_list[j] = tmp
            }
        }
    }

    # Separatori
    sep_double = "====================================================================================="
    sep_single = "-------------------------------------------------------------------------------------"

    # Intestazione del report
    "date +\"%Y-%m-%d %H:%M:%S\"" | getline current_time
    close("date +\"%Y-%m-%d %H:%M:%S\"")

    print sep_double
    print "  REPORT ESTRAZIONE TOP SCORES DIFFDOCK E ANALISI STATISTICA (BASH/SH)"
    print sep_double
    print "Data generazione : " current_time
    print "Cartella analizzata: " input_dir
    print "File SDF analizzati: " total_files
    print "Criterio selezione : Top " top_n " (Punteggio più basso = Migliore)"
    print "Convenzione Dev.Std: Deviazione standard campionaria (s, N-1)"
    print sep_double
    print ""

    # Sezione per ciascuna modalità
    modes_order[0] = "DOMAIN"
    modes_order[1] = "MONOMER"
    mode_labels["DOMAIN"] = "DOMINIO (DOMAIN)"
    mode_labels["MONOMER"] = "MONOMERO (MONOMER)"

    for (m_idx = 0; m_idx < 2; m_idx++) {
        m = modes_order[m_idx]
        print sep_double
        print "  SEZIONE: " mode_labels[m]
        print sep_double
        print ""

        for (p_idx = 0; p_idx < num_peps; p_idx++) {
            pep = pep_list[p_idx]
            total_avail = count_pm[m, pep] + 0

            if (total_avail == 0) {
                continue
            }

            # Ordina le pose per score crescente (Bubble sort)
            for (i = 1; i < total_avail; i++) {
                for (j = i + 1; j <= total_avail; j++) {
                    if (scores_pm[m, pep, i] > scores_pm[m, pep, j]) {
                        tmp_s = scores_pm[m, pep, i]
                        tmp_r = runs_pm[m, pep, i]
                        tmp_f = files_pm[m, pep, i]

                        scores_pm[m, pep, i] = scores_pm[m, pep, j]
                        runs_pm[m, pep, i] = runs_pm[m, pep, j]
                        files_pm[m, pep, i] = files_pm[m, pep, j]

                        scores_pm[m, pep, j] = tmp_s
                        runs_pm[m, pep, j] = tmp_r
                        files_pm[m, pep, j] = tmp_f
                    }
                }
            }

            k = (total_avail < top_n) ? total_avail : top_n
            n_considered[m, pep] = k

            # Calcolo media e deviazione standard
            sum_s = 0.0
            score_list_str = ""
            for (i = 1; i <= k; i++) {
                s = scores_pm[m, pep, i]
                sum_s += s
                if (i == 1) {
                    min_val = s
                    max_val = s
                    score_list_str = sprintf("%.3f", s)
                } else {
                    if (s < min_val) min_val = s
                    if (s > max_val) max_val = s
                    score_list_str = score_list_str sprintf(", %.3f", s)
                }
            }
            summary_scores[m, pep] = score_list_str

            mean_val = sum_s / k
            mean_pm[m, pep] = mean_val

            # Deviazione standard campionaria (s, N-1) e popolazione (sigma, N)
            if (k > 1) {
                sum_sq_diff = 0.0
                for (i = 1; i <= k; i++) {
                    diff = scores_pm[m, pep, i] - mean_val
                    sum_sq_diff += (diff * diff)
                }
                std_sample = sqrt(sum_sq_diff / (k - 1))
                std_pop = sqrt(sum_sq_diff / k)
                std_s_str = sprintf("%.4f", std_sample)
                std_p_str = sprintf("%.4f", std_pop)
                stdev_pm[m, pep] = std_sample
                has_stdev[m, pep] = 1
            } else {
                std_s_str = "N/A (N=1)"
                std_p_str = "0.0000"
                has_stdev[m, pep] = 0
            }

            # Stampa dettagliata per il peptide
            print "Peptide: " pep
            printf "  Totale pose disponibili: %d | Pose considerate nella Top %d: %d\n", total_avail, top_n, k
            print "  Dettaglio Top " k " pose:"
            for (i = 1; i <= k; i++) {
                printf "    [%d] Score: %7.3f  |  Run %02d  |  File: %s\n", i, scores_pm[m, pep, i], runs_pm[m, pep, i], files_pm[m, pep, i]
            }
            print "  Statistiche sui Top Scores:"
            printf "    -> Media (Mean)              : %.4f\n", mean_val
            printf "    -> Dev. Standard Campionaria : %s\n", std_s_str
            printf "    -> Dev. Standard Popolazione : %s\n", std_p_str
            printf "    -> Min: %.3f  |  Max: %.3f\n", min_val, max_val
            print sep_single
        }

        # Tabella riassuntiva
        print ""
        print "TABELLA RIASSUNTIVA - " mode_labels[m]
        print sep_single
        printf "%-16s | %-3s | %-33s | %-8s | %-11s\n", "Peptide", "N", "Scores Estratti", "Media", "Dev.Std (s)"
        print sep_single
        for (p_idx = 0; p_idx < num_peps; p_idx++) {
            pep = pep_list[p_idx]
            if (count_pm[m, pep] + 0 == 0) continue
            k = n_considered[m, pep]
            s_str = (has_stdev[m, pep] == 1) ? sprintf("%.4f", stdev_pm[m, pep]) : "N/A"
            printf "%-16s | %-3d | %-33s | %-8.4f | %-11s\n", pep, k, summary_scores[m, pep], mean_pm[m, pep], s_str
        }
        print sep_single
        print "\n"
    }

    # Confronto Globale: DOMINIO vs MONOMERO
    print sep_double
    print "  CONFRONTO DIRETTO: DOMINIO vs MONOMERO"
    print sep_double
    printf "%-16s | %-26s | %-26s | %-22s\n", "Peptide", "Dominio (Media +/- Std)", "Monomero (Media +/- Std)", "Delta Media (Dom-Mon)"
    print sep_single

    for (p_idx = 0; p_idx < num_peps; p_idx++) {
        pep = pep_list[p_idx]
        has_dom = (count_pm["DOMAIN", pep] + 0 > 0)
        has_mon = (count_pm["MONOMER", pep] + 0 > 0)

        if (has_dom) {
            d_mean = mean_pm["DOMAIN", pep]
            d_std = (has_stdev["DOMAIN", pep] == 1) ? sprintf("%.4f", stdev_pm["DOMAIN", pep]) : "N/A"
            dom_col = sprintf("%.4f +/- %s", d_mean, d_std)
        } else {
            dom_col = "N/A"
        }

        if (has_mon) {
            m_mean = mean_pm["MONOMER", pep]
            m_std = (has_stdev["MONOMER", pep] == 1) ? sprintf("%.4f", stdev_pm["MONOMER", pep]) : "N/A"
            mon_col = sprintf("%.4f +/- %s", m_mean, m_std)
        } else {
            mon_col = "N/A"
        }

        if (has_dom && has_mon) {
            delta = d_mean - m_mean
            delta_col = sprintf("%+.4f", delta)
        } else {
            delta_col = "N/A"
        }

        printf "%-16s | %-26s | %-26s | %-22s\n", pep, dom_col, mon_col, delta_col
    }

    print sep_single
    print "\n" sep_double
    print "  FINE DEL REPORT"
    print sep_double
}' > "$OUTPUT_FILE"

echo "[SUCCESSO] Analisi completata. Report salvato in: $OUTPUT_FILE"
cat "$OUTPUT_FILE"
