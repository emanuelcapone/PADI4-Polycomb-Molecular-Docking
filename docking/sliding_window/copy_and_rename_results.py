import os
import shutil
import re

# Directory base
base_dir = r"c:\Users\Emanuel\Desktop\Sliding Window"
output_dir = os.path.join(base_dir, "all_results")

# Configurazione cartelle di origine e nomi peptidi
peptides_config = [
    {
        "folder": "01_RINGwt_7aa",
        "peptide_name": "01_RING1wt"
    },
    {
        "folder": "02_RING1cit_7aa",
        "peptide_name": "02_RING1cit"
    },
    {
        "folder": "03_RYBPwt_7aa",
        "peptide_name": "03_RYBPwt"
    },
    {
        "folder": "04_RYBPcit53_7aa",
        "peptide_name": "04_RYBPcit53"
    },
    {
        "folder": "05_RYBPcit56_7aa",
        "peptide_name": "05_RYBPcit56"
    }
]

# Crea cartella di destinazione se non esiste
os.makedirs(output_dir, exist_ok=True)

copied_count = 0
skipped_count = 0

print(f"=== INIZIO COPIA E RINOMINA FILE RESULTS IN '{output_dir}' ===")

for config in peptides_config:
    src_folder = os.path.join(base_dir, config["folder"], "results")
    peptide_name = config["peptide_name"]
    
    if not os.path.exists(src_folder):
        print(f"Cartella non trovata: {src_folder}")
        continue
    
    print(f"\nElaborazione cartella: {src_folder}")
    
    # Processa sia 'domain' che 'monomer'
    for target_type in ["domain", "monomer"]:
        target_path = os.path.join(src_folder, target_type)
        if not os.path.exists(target_path):
            continue
            
        target_label = target_type.upper() # "DOMAIN" o "MONOMER"
        
        # Scorri le sottocartelle win#
        for win_dir in os.listdir(target_path):
            win_path = os.path.join(target_path, win_dir)
            if not os.path.isdir(win_path):
                continue
                
            # Estrai numero di finestra (es. win5 -> w5, win10 -> w10)
            win_match = re.match(r"^win(\d+)$", win_dir, re.IGNORECASE)
            if not win_match:
                continue
            
            window_code = f"w{win_match.group(1)}"
            
            # Scorri i file nella cartella win#
            for fname in os.listdir(win_path):
                file_path = os.path.join(win_path, fname)
                if not os.path.isfile(file_path):
                    continue
                
                # Determina nuova estensione/suffisso
                if fname.endswith(".log"):
                    new_fname = f"{peptide_name}_{window_code}_{target_label}.log"
                elif fname.endswith("_out.pdbqt"):
                    new_fname = f"{peptide_name}_{window_code}_{target_label}_out.pdbqt"
                elif fname.endswith(".pdbqt"):
                    new_fname = f"{peptide_name}_{window_code}_{target_label}_out.pdbqt"
                else:
                    print(f"  [IGNORATO - Estensione sconosciuta] {fname}")
                    skipped_count += 1
                    continue
                
                dst_path = os.path.join(output_dir, new_fname)
                shutil.copy2(file_path, dst_path)
                print(f"  [COPIATO] {fname} -> {new_fname}")
                copied_count += 1

print(f"\nOperazione completata. File copiati: {copied_count}, File ignorati: {skipped_count}")
