#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Script per rinominare le finestre RYBP in 03_RYBPwt, 04_RYBPcit53, 05_RYBPcit56
secondo la nuova nomenclatura Master:

Window (Master) | Vecchia nomenclatura
W01             | W8
W02             | W7
W03             | W6
W04             | W5
W05             | W4
W06             | W3
W07             | W2
W08             | W1
W09..W13        | Invariate (W09..W13)
"""

import os
import re

WINDOW_MAP = {
    1: 8,
    2: 7,
    3: 6,
    4: 5,
    5: 4,
    6: 3,
    7: 2,
    8: 1
}

BASE_DIR = os.path.dirname(os.path.abspath(__file__))

TARGET_FOLDERS = [
    os.path.join(BASE_DIR, "03_RYBPwt", "results"),
    os.path.join(BASE_DIR, "03_RYBPwt", "logs"),
    os.path.join(BASE_DIR, "04_RYBPcit53", "results"),
    os.path.join(BASE_DIR, "04_RYBPcit53", "logs"),
    os.path.join(BASE_DIR, "05_RYBPcit56", "results"),
    os.path.join(BASE_DIR, "05_RYBPcit56", "logs"),
]

def rename_windows():
    total_renamed = 0
    
    for folder in TARGET_FOLDERS:
        if not os.path.exists(folder):
            print(f"[SKIP] Cartella non trovata: {folder}")
            continue
        
        print(f"\n==========================================")
        print(f"Elaborazione cartella: {folder}")
        print(f"==========================================")
        
        files = sorted(os.listdir(folder))
        folder_actions = []
        
        for fname in files:
            match = re.search(r"_w(\d+)_", fname)
            if not match:
                print(f"  [IGNORATO] {fname}")
                continue
            
            old_win = int(match.group(1))
            if old_win in WINDOW_MAP:
                new_win = WINDOW_MAP[old_win]
                old_tag = f"_w{old_win}_"
                new_tag = f"_w{new_win}_"
                temp_tag = f"_wTEMP{old_win}_"
                
                new_fname = fname.replace(old_tag, new_tag)
                temp_fname = fname.replace(old_tag, temp_tag)
                
                old_path = os.path.join(folder, fname)
                temp_path = os.path.join(folder, temp_fname)
                final_path = os.path.join(folder, new_fname)
                
                folder_actions.append((old_path, temp_path, final_path, fname, new_fname))
            else:
                print(f"  [INVARIATO] {fname} (finestra w{old_win})")
        
        # Fase 1: Rinomina a nomi temporanei per evitare sovrascrizioni/collisioni durante lo swap
        print("\n  --- Fase 1: Rinomina a nomi temporanei ---")
        for old_path, temp_path, final_path, fname, new_fname in folder_actions:
            os.rename(old_path, temp_path)
            print(f"    [TEMP] {fname} -> {os.path.basename(temp_path)}")
        
        # Fase 2: Rinomina dai nomi temporanei ai nomi finali
        print("\n  --- Fase 2: Rinomina ai nomi finali ---")
        for old_path, temp_path, final_path, fname, new_fname in folder_actions:
            os.rename(temp_path, final_path)
            print(f"    [OK] {fname} -> {new_fname}")
            total_renamed += 1
            
    print(f"\n==========================================")
    print(f"COMPLETATO: {total_renamed} file rinominati con successo!")
    print(f"==========================================")

if __name__ == "__main__":
    rename_windows()
