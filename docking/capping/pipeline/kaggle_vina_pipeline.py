# %% [markdown]
# # AutoDock Vina su Kaggle: pipeline completa
#
# Il notebook lavora su un sistema alla volta. Modificare soltanto TARGET_SYSTEM.
# I PDB dei ligandi devono essere v04final già protonati.

# %%
import os
import re
import glob
import shutil
import subprocess
import time
from pathlib import Path
import pandas as pd

TARGET_SYSTEM = os.environ.get("KAGGLE_TARGET_SYSTEM", "01_RING1wt")
REBUILD_HYDROGENS = True
RUN_ONLY = ["w8", "w9", "w10", "w11"]
RIGID_FALLBACK = True  # usa -xr se Open Babel produce ROOT multipli/non valido

VINA_VERSION = "1.2.5"
WORKING_DIR = Path("/kaggle/working")
RESULTS_DIR = WORKING_DIR / "results"
LOGS_DIR = WORKING_DIR / "logs"
LIGANDS_DIR = WORKING_DIR / "sanitized_ligands"
RECEPTORS_DIR = WORKING_DIR / "sanitized_receptors"
CONFIG_PATH = WORKING_DIR / "config.cfg"

for directory in (RESULTS_DIR, LOGS_DIR, LIGANDS_DIR, RECEPTORS_DIR):
    directory.mkdir(parents=True, exist_ok=True)

print(f"=== Pipeline Vina per {TARGET_SYSTEM} ===")

# %% [markdown]
# ## Installazione dipendenze

# %%
def run_checked(command, **kwargs):
    print("$", " ".join(map(str, command)) if isinstance(command, list) else command)
    result = subprocess.run(command, text=True, **kwargs)
    if result.returncode != 0:
        raise RuntimeError(f"Comando fallito ({result.returncode}): {command}")
    return result

vina_bin = Path("/usr/local/bin/vina")
if not vina_bin.exists():
    run_checked([
        "bash", "-lc",
        "wget -q https://github.com/ccsb-scripps/AutoDock-Vina/releases/download/v1.2.5/vina_1.2.5_linux_x86_64 -O /tmp/vina && chmod +x /tmp/vina && mv /tmp/vina /usr/local/bin/vina"
    ])

run_checked(["bash", "-lc", "apt-get update -qq && apt-get install -y -qq openbabel dos2unix"], stdout=subprocess.DEVNULL)
print("Dipendenze pronte.")

# %% [markdown]
# ## Ricerca input

# %%
def find_directory(name):
    matches = []
    for root, dirs, files in os.walk("/kaggle/input"):
        if name in dirs:
            matches.append(Path(root) / name)
    if not matches:
        raise FileNotFoundError(f"Cartella non trovata in /kaggle/input: {name}")
    if len(matches) > 1:
        print("Cartelle candidate:", matches)
    return matches[0]

peptide_dir = find_directory(TARGET_SYSTEM)
receptor_dir = find_directory("receptor")
raw_ligands = sorted(peptide_dir.glob("*.pdb"))
raw_receptors = sorted(receptor_dir.glob("*.pdbqt"))

if RUN_ONLY:
    wanted = {x.lower() for x in RUN_ONLY}
    raw_ligands = [p for p in raw_ligands if any(f"_{w}_" in p.name.lower() for w in wanted)]

if not raw_ligands:
    raise FileNotFoundError(f"Nessun PDB ligando trovato in {peptide_dir}")
if not raw_receptors:
    raise FileNotFoundError(f"Nessun PDBQT recettore trovato in {receptor_dir}")

print("Ligandi:", len(raw_ligands))
print("Recettori:", len(raw_receptors))

# %% [markdown]
# ## Conversione PDB → MOL2 → PDBQT
#
# La conversione viene controllata. Gli errori Open Babel non vengono nascosti.

# %%
def convert_pdb_to_pdbqt(src_pdb, dst_pdbqt, rigid=False):
    temp_mol2 = dst_pdbqt.with_name(dst_pdbqt.stem + "_temp.mol2")
    hydrogen_flag = ["-h"] if REBUILD_HYDROGENS else []

    command1 = ["obabel", "-ipdb", str(src_pdb), "-omol2", "-O", str(temp_mol2), *hydrogen_flag]
    r1 = subprocess.run(command1, capture_output=True, text=True)
    if r1.returncode != 0 or not temp_mol2.exists():
        raise RuntimeError(f"Conversione PDB→MOL2 fallita per {src_pdb.name}: {r1.stderr}")

    command2 = ["obabel", "-imol2", str(temp_mol2), "-opdbqt", "-O", str(dst_pdbqt), "--partialcharge", "gasteiger"]
    if rigid:
        command2.append("-xr")
    r2 = subprocess.run(command2, capture_output=True, text=True)
    temp_mol2.unlink(missing_ok=True)
    if r2.returncode != 0 or not dst_pdbqt.exists():
        raise RuntimeError(f"Conversione MOL2→PDBQT fallita per {src_pdb.name}: {r2.stderr}")

    subprocess.run(["dos2unix", str(dst_pdbqt)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

def validate_pdbqt(path):
    lines = [line.rstrip("\n") for line in path.read_text(errors="replace").splitlines()]
    root = [i for i, line in enumerate(lines) if line == "ROOT"]
    endroot = [i for i, line in enumerate(lines) if line == "ENDROOT"]
    branches = [line for line in lines if line.startswith("BRANCH")]
    endbranches = [line for line in lines if line.startswith("ENDBRANCH")]
    torsdof = [i for i, line in enumerate(lines) if line.startswith("TORSDOF")]
    errors = []
    if len(root) == 0 and len(endroot) == 0 and not branches and not endbranches:
        return True, "ok (ligando rigido)"
    if len(root) != 1: errors.append(f"ROOT={len(root)}")
    if len(endroot) != 1: errors.append(f"ENDROOT={len(endroot)}")
    if len(branches) != len(endbranches): errors.append("BRANCH/ENDBRANCH non bilanciati")
    if root and endroot and root[0] > endroot[0]: errors.append("ROOT dopo ENDROOT")
    if torsdof and torsdof[-1] != len(lines) - 1: errors.append("TORSDOF non è l'ultima riga")
    if errors:
        return False, "; ".join(errors)
    return True, "ok"

def normalize_rigid_pdbqt(path):
    """Wrap a rigid Open Babel PDBQT in the ROOT block expected by Vina."""
    source = path.read_text(errors="replace").splitlines()
    atom_lines = [line for line in source if line.startswith(("ATOM", "HETATM"))]
    if not atom_lines:
        raise RuntimeError(f"Nessun atomo trovato nel PDBQT rigido: {path.name}")
    remarks = [line for line in source if line.startswith("REMARK")]
    normalized = remarks + ["ROOT"] + atom_lines + ["ENDROOT", "TORSDOF 0", ""]
    path.write_text("\n".join(normalized), newline="\n")

ligands = []
conversion_errors = []
for src in raw_ligands:
    dst = LIGANDS_DIR / src.with_suffix(".pdbqt").name
    try:
        convert_pdb_to_pdbqt(src, dst)
        valid, detail = validate_pdbqt(dst)
        if not valid and RIGID_FALLBACK:
            print(f"⚠️ {src.name}: retry con ligando rigido (-xr)")
            convert_pdb_to_pdbqt(src, dst, rigid=True)
            normalize_rigid_pdbqt(dst)
            valid, detail = validate_pdbqt(dst)
        if not valid:
            conversion_errors.append((src.name, detail))
            print(f"❌ PDBQT non valido: {src.name} — {detail}")
        else:
            ligands.append(dst)
            print(f"✅ {src.name} → {dst.name}")
    except Exception as exc:
        conversion_errors.append((src.name, str(exc)))
        print(f"❌ {src.name}: {exc}")

if conversion_errors:
    print("\nConversioni fallite o PDBQT non validi:")
    for name, detail in conversion_errors:
        print(" -", name, ":", detail)
if not ligands:
    raise RuntimeError("Nessun ligando PDBQT valido.")

receptors = []
for src in raw_receptors:
    dst = RECEPTORS_DIR / src.name
    shutil.copy2(src, dst)
    subprocess.run(["dos2unix", str(dst)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    receptors.append(dst)

# %% [markdown]
# ## Configurazione Vina

# %%
CONFIG_PATH.write_text("""center_x = -0.34
center_y = 46.38
center_z = 63.47
size_x = 50
size_y = 50
size_z = 50
exhaustiveness = 8
num_modes = 10
energy_range = 3
""", newline="\n")

# %% [markdown]
# ## Esecuzione delle simulazioni

# %%
def receptor_tag(path):
    name = path.name.lower()
    if "domain" in name: return "DOMAIN"
    if "monomer" in name: return "MONOMER"
    return path.stem

start_time = time.time()
run_rows = []
for receptor in receptors:
    tag = receptor_tag(receptor)
    print(f"\n--- Recettore: {tag} ({receptor.name}) ---")
    for ligand in ligands:
        match = re.search(r"(w\d+)", ligand.name, re.I)
        window = match.group(1).lower() if match else "w_unknown"
        job = f"{TARGET_SYSTEM}_{window}_{tag}_out"
        out_path = RESULTS_DIR / f"{job}.pdbqt"
        log_path = LOGS_DIR / f"{job}.log"
        command = ["vina", "--config", str(CONFIG_PATH), "--receptor", str(receptor), "--ligand", str(ligand), "--cpu", "4", "--out", str(out_path)]
        print(f"[RUNNING] {job} ...", end="", flush=True)
        with log_path.open("w") as log:
            result = subprocess.run(command, stdout=log, stderr=subprocess.PIPE, text=True)
        ok = result.returncode == 0
        print(" completato" if ok else " ERRORE")
        if not ok:
            print(result.stderr.strip())
        run_rows.append({"Sistema": TARGET_SYSTEM, "Finestra": window, "Recettore": tag, "Job": job, "Successo": ok, "Log": log_path.name})

print(f"Tempo totale: {(time.time()-start_time)/60:.2f} minuti")

# %% [markdown]
# ## Parsing dei risultati

# %%
def parse_vina_log(path):
    if not path.exists(): return None
    for line in path.read_text(errors="replace").splitlines():
        parts = line.split()
        if len(parts) >= 2 and parts[0] == "1":
            try: return float(parts[1])
            except ValueError: pass
    return None

summary = []
for row in run_rows:
    log_path = LOGS_DIR / row["Log"]
    row = dict(row)
    row["Mode1_DeltaG_kcal_mol"] = parse_vina_log(log_path)
    summary.append(row)
df = pd.DataFrame(summary)
csv_path = WORKING_DIR / f"{TARGET_SYSTEM}_vina_summary.csv"
df.to_csv(csv_path, index=False)
print(df.to_string(index=False))

# %% [markdown]
# ## ZIP finale

# %%
zip_base = WORKING_DIR / f"{TARGET_SYSTEM}_results"
archive = shutil.make_archive(str(zip_base), "zip", WORKING_DIR, "results")
print("Risultati:", archive)
print("Summary:", csv_path)
