# Procedura completa per la preparazione dei peptidi a finestra

Questa memoria descrive la procedura usata per preparare i peptidi secondo il protocollo del professore:

```text
G–finestra–G → costruzione ChimeraX → v01
→ ACE/NHE → v02
→ protonazione addh → v03
→ ATOM e rimozione CONECT → v04final
```

## 1. Struttura delle cartelle

La struttura utilizzata è:

```text
Capping/
├── ligands/
├── pipeline/
├── v01/
│   ├── 01_RING1wt/
│   ├── 02_RING1cit/
│   ├── 03_RYBPwt/
│   ├── 04_RYBPcit53/
│   └── 05_RYBPcit56/
├── v02/
├── v03/
├── v04final/
└── v01_cit/
```

I file originali `v01` vengono conservati separatamente dai file modificati.

## 2. Generazione delle finestre

Lo script `05_generate_peptide_configs.py` genera 67 finestre da 7 residui, con Gly artificiale iniziale e finale.

```text
cd C:\Users\Emanuel\Desktop\Capping\pipeline
python 05_generate_peptide_configs.py --out windows --length 7
```

Le sequenze `.seq` usano il codice a una lettera richiesto da ChimeraX. Per esempio:

```text
GDGASEIEG
```

Per le finestre citrullinate, `R` è un segnaposto temporaneo per Arg.

## 3. Costruzione del modello `v01` in ChimeraX

Per ogni file `.seq`:

1. aprire la sequenza;
2. costruire il peptide con `build start`;
3. usare `φ = 180°`, `ψ = 180°` per i residui normali;
4. usare `φ = -60°`, `ψ = 0°` per ogni Pro;
5. controllare visivamente i clash;
6. applicare le correzioni laterali specifiche;
7. salvare il PDB in `v01\<peptide>`.

Esempio:

```text
build start peptide RING1_w1 GDGASEIEG 180,180 180,180 180,180 180,180 180,180 180,180 180,180 180,180 rotLib Dunbrack
```

### Correzioni RING1

Per le finestre che contengono Arg e His problematici:

```text
torsion /A:<Arg>@CA /A:<Arg>@CB /A:<Arg>@CG /A:<Arg>@CD -120
torsion /A:<Arg>@CB /A:<Arg>@CG /A:<Arg>@CD /A:<Arg>@NE -180
torsion /A:<His>@N /A:<His>@CA /A:<His>@CB /A:<His>@CG -120
```

Gli identificativi vanno verificati con:

```text
info residues
```

### Correzioni RYBP

Per le finestre RYBP interessate dalla Lys vicina alla Pro:

```text
torsion /A:<Lys>@N /A:<Lys>@CA /A:<Lys>@CB /A:<Lys>@CG 120
torsion /A:<Lys>@CB /A:<Lys>@CG /A:<Lys>@CD /A:<Lys>@CE -60
```

Le correzioni si applicano solo se il residuo è presente nella finestra.

## 4. Capping automatico: `v01 → v02`

Lo script `02_cap_pdb.py` lavora per peptide. Legge tutti i PDB da `v01\<peptide>` e crea automaticamente `v02\<peptide>`.

```text
python 02_cap_pdb.py 01_RING1wt
python 02_cap_pdb.py 02_RING1cit
python 02_cap_pdb.py 03_RYBPwt
python 02_cap_pdb.py 04_RYBPcit53
python 02_cap_pdb.py 05_RYBPcit56
```

Il capping applicato è:

- Gly iniziale → `ACE`;
- atomi conservati in ACE: `C`, `O`, `CH3`;
- Gly finale → `NHE`;
- atomo conservato in NHE: `N`.

Il terminale C utilizzato è `NHE`, coerentemente con i ligandi completi di riferimento.

## 5. Citrullina RING1

Per `02_RING1cit`, la CIT si trova nella posizione interna 11. Le finestre interessate sono `W05–W11`.

I file `v01` vengono prima costruiti con Arg come segnaposto. Poi:

```text
python 06_replace_arg_with_cit.py
```

Lo script crea i file in:

```text
v01_cit\02_RING1cit
```

La sostituzione:

- rinomina `ARG` in `CIT`;
- converte `NH2` in `OH2`;
- mantiene `NE`, `CZ`, `NH1`;
- corregge `SEQRES`;
- aggiunge i record `CONECT` della catena laterale CIT.

Le finestre RING1 non contenenti CIT possono essere riutilizzate dalla variante wild type.

## 6. Citrullina RYBP

Per `04_RYBPcit53`, la CIT è nella posizione interna 6. Sono interessate `W01–W06`.

```text
python 07_replace_arg_with_cit_rybp.py 04_RYBPcit53
```

Per `05_RYBPcit56`, la CIT è nella posizione interna 9. Sono interessate `W03–W09`.

```text
python 07_replace_arg_with_cit_rybp.py 05_RYBPcit56
```

I risultati vengono creati in:

```text
v01_cit\04_RYBPcit53
v01_cit\05_RYBPcit56
```

Anche questo script conserva i file originali e aggiunge la connettività della CIT.

## 7. Verifica della CIT in ChimeraX

Prima della protonazione controllare:

```text
info residues
info atoms /A:<numero_CIT>
```

La CIT deve contenere:

```text
N, CA, C, O, CB, CG, CD, NE, CZ, NH1, OH2
```

Il file `v01` non deve ancora contenere idrogeni aggiunti automaticamente; questo è normale.

## 8. Protonazione: `v02 → v03`

Aprire ciascun file `v02` in ChimeraX, eseguire:

```text
addh
```

Controllare la presenza degli idrogeni e salvare il risultato in:

```text
v03\<peptide>
```

Esempi di nomi:

```text
01_RING1wt_W08_v03.pdb
05_RYBPcit56_W05_v03.pdb
```

## 9. Normalizzazione finale: `v03 → v04final`

Lo script `03_fix_pdb.py` legge tutti i file dalla cartella `v03\<peptide>` e crea automaticamente `v04final\<peptide>`.

```text
python 03_fix_pdb.py 01_RING1wt
python 03_fix_pdb.py 02_RING1cit
python 03_fix_pdb.py 03_RYBPwt
python 03_fix_pdb.py 04_RYBPcit53
python 03_fix_pdb.py 05_RYBPcit56
```

Lo script:

- converte `HETATM` in `ATOM`;
- rimuove i record `CONECT`;
- conserva ACE, NHE e CIT.

## 10. Controlli finali

Ogni `v04final` deve avere:

```text
ACE–finestra–NHE
```

Per le varianti citrullinate:

```text
ACE–finestra–CIT–NHE
```

Controllare inoltre:

- `ACE` con `CH3`, `C`, `O` e tre idrogeni;
- `NHE` con `N`, `H1`, `H2`;
- `CIT` con gli atomi del template originale;
- assenza di `ARG` nella posizione citrullinata;
- assenza di record `CONECT` nel file finale;
- tutti gli atomi marcati `ATOM`;
- eventuali clash sterici annotati e documentati.

## 11. Risultati già verificati

Sono stati verificati positivamente esempi di:

- `01_RING1wt_W08_v04final`;
- `02_RING1cit_W08_v04final`;
- `03_RYBPwt_W01_v04final`;
- `05_RYBPcit56_W05_v04final`.

Il file `05_RYBPcit56_W05_v04final` presenta correttamente:

```text
ACE–THR–SER–THR–ARG–LYS–PRO–CIT–NHE
```

## 14. Risultati AutoDock Vina dopo la minimizzazione ISOLDE

Report generato il `2026-08-07 18:19:18` per RING1 WT/CIT su PADI4.

### Sorgenti utilizzate

```text
w1–w7, w12–w14 → 01_RING1wt_results / 02_RING1cit_results
w8–w11         → 01_RING1wt_min_results / 02_RING1cit_min_results
```

Le finestre `W08–W11` sono quindi state calcolate usando i modelli minimizzati con ISOLDE, sia per WT sia per CIT.

### RING1 — recettore DOMAIN

| Finestra | Sorgente | WT Mode1 | WT Top3 | CIT Mode1 | CIT Top3 | ΔΔG Mode1 | Arg/CIT |
|---|---:|---:|---:|---:|---:|---:|---|
| W01 | std | -8.951 | -8.803 | -8.951 | -8.803 | +0.000 | no |
| W02 | std | -9.167 | -9.062 | -9.167 | -9.062 | +0.000 | no |
| W03 | std | -7.956 | -7.628 | -7.956 | -7.628 | +0.000 | no |
| W04 | std | -8.646 | -8.579 | -8.646 | -8.579 | +0.000 | no |
| W05 | std | -9.531 | -9.073 | -9.138 | -8.975 | +0.393 | sì, pos. 7 |
| W06 | std | -9.184 | -8.951 | -9.075 | -8.982 | +0.109 | sì, pos. 6 |
| W07 | std | -9.587 | -9.287 | -9.813 | -9.536 | -0.226 | sì, pos. 5 |
| W08 | min | -10.670 | -10.450 | -11.250 | -11.193 | -0.580 | sì, pos. 4 |
| W09 | min | -9.938 | -9.720 | -10.120 | -9.869 | -0.182 | sì, pos. 3 |
| W10 | min | -9.883 | -9.719 | -9.831 | -9.787 | +0.052 | sì, pos. 2 |
| W11 | min | -9.152 | -8.853 | -9.223 | -8.969 | -0.071 | sì, pos. 1 |
| W12 | std | -8.250 | -8.178 | -8.250 | -8.178 | +0.000 | no |
| W13 | std | -8.432 | -8.287 | -8.432 | -8.287 | +0.000 | no |
| W14 | std | -8.722 | -8.697 | -8.722 | -8.697 | +0.000 | no |

### RING1 — recettore MONOMER

| Finestra | Sorgente | WT Mode1 | WT Top3 | CIT Mode1 | CIT Top3 | ΔΔG Mode1 | Arg/CIT |
|---|---:|---:|---:|---:|---:|---:|---|
| W01 | std | -8.505 | -8.373 | -8.505 | -8.373 | +0.000 | no |
| W02 | std | -8.984 | -8.732 | -8.984 | -8.732 | +0.000 | no |
| W03 | std | -8.827 | -8.743 | -8.827 | -8.743 | +0.000 | no |
| W04 | std | -8.556 | -8.516 | -8.556 | -8.516 | +0.000 | no |
| W05 | std | -8.957 | -8.599 | -9.119 | -9.041 | -0.162 | sì, pos. 7 |
| W06 | std | -9.054 | -9.001 | -9.252 | -8.834 | -0.198 | sì, pos. 6 |
| W07 | std | -9.786 | -9.377 | -9.805 | -9.644 | -0.019 | sì, pos. 5 |
| W08 | min | -10.710 | -10.308 | -10.800 | -10.593 | -0.090 | sì, pos. 4 |
| W09 | min | -10.550 | -10.323 | -9.884 | -9.360 | +0.666 | sì, pos. 3 |
| W10 | min | -10.300 | -10.283 | -10.380 | -9.962 | -0.080 | sì, pos. 2 |
| W11 | min | -8.898 | -8.762 | -8.844 | -8.616 | +0.054 | sì, pos. 1 |
| W12 | std | -8.811 | -8.573 | -8.811 | -8.573 | +0.000 | no |
| W13 | std | -8.608 | -8.328 | -8.608 | -8.328 | +0.000 | no |
| W14 | std | -8.603 | -8.248 | -8.603 | -8.248 | +0.000 | no |

### Interpretazione sintetica

- Le finestre che non contengono Arg/CIT (`W01–W04` e `W12–W14`) hanno risultati identici tra WT e CIT, come atteso.
- Nel DOMAIN, la citrullinazione favorisce maggiormente `W08` (`ΔΔG = -0.580 kcal/mol`) e `W09` (`-0.182 kcal/mol`).
- Nel DOMAIN, `W05` mostra invece una riduzione dell’affinità prevista (`+0.393 kcal/mol`).
- Nel MONOMER, il miglioramento più evidente è in `W06` (`-0.198 kcal/mol`), mentre `W09` mostra il peggioramento più marcato (`+0.666 kcal/mol`).
- La minimizzazione ha consentito di completare il docking delle finestre problematiche `W08–W11`, ma i risultati `min` devono essere confrontati con le finestre `std` tenendo conto della diversa preparazione geometrica.
- I valori riportati sono energie di docking Mode1; `ΔΔG Mode1` è calcolato come `CIT Mode1 − WT Mode1`. Valori negativi indicano un docking CIT più favorevole secondo Vina.

Il dettaglio completo dei dieci modi di docking per ogni finestra è conservato nel report Kaggle del `2026-08-07`.

## 15. Risultati RYBP — report precedente

Report energetico completo generato il `2026-08-03 10:15:49`. In questo report le finestre RYBP non utilizzano la selezione `min` di RING1.

La notazione `pN` indica la posizione relativa dell’Arg/CIT all’interno della finestra.

### RYBP — recettore DOMAIN

| Finestra | WT Mode1 | WT Top3 | CIT53 Mode1 | CIT53 Top3 | CIT56 Mode1 | CIT56 Top3 | Arg53 | Arg56 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| W01 | -8.382 | -8.360 | -8.769 | -8.391 | -8.382 | -8.360 | p6 | — |
| W02 | -9.338 | -9.166 | -9.168 | -9.087 | -9.338 | -9.166 | p5 | — |
| W03 | -8.821 | -8.799 | -9.474 | -9.450 | -9.088 | -8.976 | p4 | p7 |
| W04 | -8.564 | -8.315 | -8.684 | -8.644 | -9.046 | -8.801 | p3 | p6 |
| W05 | -8.963 | -8.742 | -8.124 | -7.955 | -8.555 | -8.470 | p2 | p5 |
| W06 | -8.337 | -8.219 | -8.302 | -8.125 | -8.116 | -8.029 | p1 | p4 |
| W07 | -8.656 | -8.437 | -8.656 | -8.437 | -9.203 | -8.898 | — | p3 |
| W08 | -9.218 | -8.820 | -9.218 | -8.820 | -9.335 | -9.121 | — | p2 |
| W09 | -8.486 | -8.398 | -8.486 | -8.398 | -9.124 | -9.079 | — | p1 |
| W10 | -8.680 | -8.667 | -8.680 | -8.667 | -8.680 | -8.667 | — | — |
| W11 | -9.136 | -8.880 | -9.136 | -8.880 | -9.136 | -8.880 | — | — |
| W12 | -8.834 | -8.503 | -8.834 | -8.503 | -8.834 | -8.503 | — | — |
| W13 | -9.338 | -9.079 | -9.338 | -9.079 | -9.338 | -9.079 | — | — |

### RYBP — recettore MONOMER

| Finestra | WT Mode1 | WT Top3 | CIT53 Mode1 | CIT53 Top3 | CIT56 Mode1 | CIT56 Top3 | Arg53 | Arg56 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| W01 | -7.617 | -7.526 | -8.419 | -8.350 | -7.617 | -7.526 | p6 | — |
| W02 | -9.322 | -9.076 | -9.200 | -8.886 | -9.322 | -9.076 | p5 | — |
| W03 | -9.895 | -9.693 | -9.230 | -9.135 | -8.828 | -8.796 | p4 | p7 |
| W04 | -9.033 | -8.918 | -8.577 | -8.531 | -8.710 | -8.640 | p3 | p6 |
| W05 | -8.341 | -8.302 | -8.703 | -8.397 | -8.656 | -8.355 | p2 | p5 |
| W06 | -9.671 | -9.222 | -8.491 | -8.278 | -8.546 | -8.447 | p1 | p4 |
| W07 | -8.003 | -7.957 | -8.003 | -7.957 | -9.172 | -9.012 | — | p3 |
| W08 | -9.273 | -8.694 | -9.273 | -8.694 | -9.035 | -8.517 | — | p2 |
| W09 | -8.643 | -8.546 | -8.643 | -8.546 | -7.938 | -7.886 | — | p1 |
| W10 | -9.451 | -9.201 | -9.451 | -9.201 | -9.451 | -9.201 | — | — |
| W11 | -9.548 | -9.491 | -9.548 | -9.491 | -9.548 | -9.491 | — | — |
| W12 | -9.155 | -9.085 | -9.155 | -9.085 | -9.155 | -9.085 | — | — |
| W13 | -8.918 | -8.476 | -8.918 | -8.476 | -8.918 | -8.476 | — | — |

### Osservazioni sintetiche sui risultati RYBP

- Le finestre senza Arg53/CIT53 o Arg56/CIT56 hanno risultati identici tra le varianti corrispondenti.
- Nel DOMAIN, CIT53 migliora maggiormente il Mode1 in `W03` rispetto a WT (`-9.474` contro `-8.821`), mentre peggiora in `W05` (`-8.124` contro `-8.963`).
- Nel DOMAIN, CIT56 mostra il miglioramento più evidente in `W07` (`-9.203` contro `-8.656`) e `W09` (`-9.124` contro `-8.486`).
- Nel MONOMER, CIT53 migliora soprattutto `W01` (`-8.419` contro `-7.617`), mentre peggiora in `W06` (`-8.491` contro `-9.671`).
- Nel MONOMER, CIT56 migliora soprattutto `W07` (`-9.172` contro `-8.003`) e `W08` (`-9.035` contro `-9.273` è invece un peggioramento di `+0.238 kcal/mol`).
- Per confronti quantitativi utilizzare sempre lo stesso recettore, la stessa finestra e lo stesso criterio Mode1/Top3.

Il report allegato contiene anche i dieci modi completi per WT, CIT53 e CIT56; le tabelle qui sopra riportano i valori sintetici Mode1 e Top3 per la memoria metodologica.

## 12. Finestre RING1 minimizzate con ISOLDE

Le finestre `01_RING1wt_min_W08–W11` possono essere trattate come un peptide separato, senza sovrascrivere i file RING1wt originali.

### Capping dei modelli minimizzati

Mettere i quattro file `v01` in:

```text
v01\01_RING1wt_min
```

Eseguire:

```text
cd C:\Users\Emanuel\Desktop\Capping\pipeline
python 02_cap_pdb.py 01_RING1wt_min
```

Protonare i file prodotti in `v02\01_RING1wt_min` con ChimeraX e salvarli in:

```text
v03\01_RING1wt_min
```

Poi finalizzare:

```text
python 03_fix_pdb.py 01_RING1wt_min
```

I file minimizzati finali saranno in:

```text
v04final\01_RING1wt_min
```

### Derivazione CIT dalle geometrie minimizzate

Per trasformare le quattro finestre minimizzate con Arg in CIT:

```text
python 06_replace_arg_with_cit.py --input-dir ..\v01\01_RING1wt_min --output-dir ..\v01_cit\02_RING1cit_min --output-prefix 02_RING1cit_min
```

Lo script usa automaticamente la numerazione della finestra e processa solo `W08–W11`. I nuovi file mantengono la geometria minimizzata di ISOLDE e vengono creati in:

```text
v01_cit\02_RING1cit_min
```

Dopo il controllo della CIT in ChimeraX, eseguire:

```text
python 02_cap_pdb.py 02_RING1cit_min --input-dir ..\v01_cit --output-dir ..\v02
```

Salvare i protonati in `v03\02_RING1cit_min` e finalizzare con:

```text
python 03_fix_pdb.py 02_RING1cit_min
```

## 13. Notebook Kaggle per le finestre minimizzate

Sono disponibili due launcher dedicati:

```text
kaggle_R01_min_W08_W11.py
kaggle_R02_min_W08_W11.py
```

Entrambi usano `kaggle_vina_pipeline.py` e lavorano soltanto su `W08–W11`.

Per usarli su Kaggle, rendere disponibile nel dataset la pipeline con questi file:

```text
kaggle_vina_pipeline.py
kaggle_R01_min_W08_W11.py
kaggle_R02_min_W08_W11.py
```

Il launcher wild type imposta automaticamente:

```text
01_RING1wt_min
```

Il launcher citrullinato imposta automaticamente:

```text
02_RING1cit_min
```
