# PADI4–Polycomb Molecular Docking

Computational structural biology and molecular docking repository for the thesis by **Emanuel Capone**, investigating the molecular interactions between **PADI4** (Peptidyl Arginine Deiminase 4) and **Polycomb** group peptides (**RING1** and **RYBP**, including wild-type and citrullinated variants).

## Repository Structure

```text
PADI4-Polycomb-Molecular-Docking/
├── thesis/                     # Thesis LaTeX source, figures, bibliography, and compiled PDFs
├── docking/
│   ├── vina/                   # AutoDock Vina docking setups, logs, structures, and scripts
│   ├── hdock/                  # HDOCK protein–peptide docking models and outputs
│   ├── sliding_window/         # 7-aa sliding-window docking scripts, CSVs, logs, and plots
│   ├── all_windows/            # Extended sliding-window docking runs and comparative analyses
│   ├── capping/                # Peptide capping preparation scripts, sequences, and structures
│   └── capping_res/            # Capping docking results, configurations, logs, and plots
├── md_minimization/
│   └── gromacs/                # GROMACS energy-minimized complexes and Vina rescoring logs
├── structures/
│   ├── alphafold_server/       # AlphaFold Server predicted complex models (.cif)
│   └── chimerax/               # ChimeraX reference structures (.cif)
└── plots/                      # Binding affinity heatmaps and energy landscape visualizations
```

## Contents Overview

### `thesis/`
Contains the complete LaTeX source code (`main.tex`, `chapters/`, `figures/`, `references.bib`), PDF/A conversion scripts (`create_pdfa.ps1`, `PDFA_def.ps`), and the compiled thesis documents (`Thesis_Capone_Emanuel_269099.pdf`, `main.pdf`).

### `docking/`
- **`vina/`**: AutoDock Vina docking inputs/outputs (`.pdbqt`, `.pdb`, `.mol2`, `.sdf`, `.log`), ChimeraX session (`.cxs`), and helper scripts.
- **`hdock/`**: HDOCK docking predictions and ranking outputs.
- **`sliding_window/` & `all_windows/`**: Automated 7-amino-acid sliding-window docking pipelines across Polycomb peptides (RING1wt, RING1cit, RYBPwt, RYBPcit53, RYBPcit56), including Python/PowerShell scripts, affinity tables (`.csv`), and per-peptide energy landscape plots.
- **`capping/` & `capping_res/`**: N-/C-terminal peptide capping workflows, configuration files, docking logs, and comparative result plots.

### `md_minimization/gromacs/`
Energy-minimized PDB structures for PADI4 (full monomer and catalytic domain) complexed with `01_RING1wt` and `03_RYBPwt`, along with post-minimization AutoDock Vina rescoring logs.

### `structures/`
- **`alphafold_server/`**: Top-ranked AlphaFold Server `.cif` models for `PADI4–RING1wt` and `PADI4–RYBPwt`.
- **`chimerax/`**: Reference `.cif` structures (`AAG.cif`, `NMM.cif`).

### `plots/`
High-level summary figures comparing binding affinities across PADI4 domain vs. monomer models, including:
- 7-aa energy landscapes for each peptide variant
- Binding affinity heatmaps (`heatmap_binding_affinity_domain.png`, `heatmap_binding_affinity_monomer.png`)
- Comparative domain vs. monomer landscapes and best-affinity summaries
