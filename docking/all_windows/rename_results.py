import os
import re

# Directory base
base_dir = os.path.dirname(os.path.abspath(__file__))

folders_to_process = [
    os.path.join(base_dir, "RING1", "results"),
    os.path.join(base_dir, "RYBP", "results"),
    os.path.join(base_dir, "RYBP", "logs"),
]

# Pattern per identificare i file con il vecchio formato
# Esempio: PADI4domain295to663_3apn_model1__RING1_w12.log
# Esempio: PADI4monomer_3apn_model1__RYBPwt_w9_out.pdbqt
pattern = re.compile(
    r"^PADI4(domain295to663_3apn_model1|monomer_3apn_model1)__(RING1|RYBPwt|RYBP)_(w\d+)(_out\.pdbqt|\.log)$",
    re.IGNORECASE
)

renamed_count = 0
skipped_count = 0

print("=== INIZIO RINOMINA FILE RESULTS ===")

for folder in folders_to_process:
    if not os.path.exists(folder):
        print(f"Cartella non trovata: {folder}")
        continue
    
    print(f"\nElaborazione cartella: {folder}")
    for fname in os.listdir(folder):
        match = pattern.match(fname)
        if match:
            target_raw, peptide, window, ext = match.groups()
            target = "DOMAIN" if "domain" in target_raw.lower() else "MONOMER"
            new_fname = f"{peptide}_{window}_{target}{ext}"
            
            old_path = os.path.join(folder, fname)
            new_path = os.path.join(folder, new_fname)
            
            print(f"  [RINOMINATO] {fname} -> {new_fname}")
            os.rename(old_path, new_path)
            renamed_count += 1
        else:
            print(f"  [IGNORATO] {fname}")
            skipped_count += 1

print(f"\nRinominazione completata. File rinominati: {renamed_count}, File ignorati: {skipped_count}")
