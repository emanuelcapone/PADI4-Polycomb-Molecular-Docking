# Sliding-window peptide capping pipeline

La pipeline conserva il protocollo indicato dal professore:

`G–finestra–G → costruzione in Chimera → v01 → ACE/NH2 → v02 → AddH → v03 → ATOM/rimozione CONECT → v04final`

## Uso

1. Completa `config.yaml` con le sequenze reali.
2. Genera le finestre:

```text
python 01_generate_windows.py --config config.yaml --out generated
```

3. Costruisci in UCSF Chimera ogni sequenza `.seq` con le impostazioni del protocollo e salva `*_v01.pdb`.
4. Applica il capping:

```text
python 02_cap_pdb.py input_v01.pdb output_v02.pdb --c-terminal NH2
```

Se tutti i file `v01` sono in `Capping/v01`, dalla cartella `pipeline` puoi processarli in blocco:

```text
python 02_cap_pdb.py --input-dir ..\v01 --output-dir ..\v02 --c-terminal NHE
```

La modalità consigliata è indicare soltanto il peptide. Se, ad esempio, i file sono in `v01\01_RING1wt`:

```text
python 02_cap_pdb.py 01_RING1wt
```

I risultati saranno creati in `v02\01_RING1wt`. Dopo `addh` e il salvataggio dei file in `v03\01_RING1wt`, esegui:

```text
python 03_fix_pdb.py 01_RING1wt
```

I file finali saranno creati in `v04final\01_RING1wt`.

5. In Chimera esegui `addh` e salva `*_v03.pdb`.
6. Normalizza il PDB finale:

```text
python 03_fix_pdb.py input_v03.pdb output_v04final.pdb
```

Se tutti i file protonati sono in `Capping/v03`, esegui:

```text
python 03_fix_pdb.py --input-dir ..\v03 --output-dir ..\v04final
```

## Sostituzione ARG → CIT

Per le finestre citrullinate `RING1cit_W05–W11`, costruisci prima i modelli `v01` usando `R`/ARG come segnaposto. Poi esegui:

```text
python 06_replace_arg_with_cit.py --input-dir ..\v01\02_RING1cit --output-dir ..\v01_cit\02_RING1cit
```

I file originali restano invariati. Lo script aggiunge anche i record `CONECT` della catena laterale CIT, necessari a ChimeraX per ricostruire correttamente la connettività durante `addh`. Controlla i nuovi file nella cartella `v01_cit`, soprattutto i clash del residuo `CIT`, prima di eseguire lo script 02 con `--input-dir ..\v01_cit`.

Il capping usa la Gly artificiale iniziale e finale: dalla prima conserva C/O/CA e la rinomina ACE; dall'ultima conserva N e la rinomina NH2 (oppure NHE). La sequenza citrullinata deve essere già rappresentata correttamente nel PDB creato da Chimera.

## Ligandi completi già disponibili

Per controllare i MOL2 presenti nella cartella `ligands` e identificare automaticamente i residui CIT:

```text
python 04_inventory_mol2.py --ligands ../ligands --out ligand_inventory.tsv
```

Questo passaggio è diagnostico: non modifica i MOL2 originali.

## Generazione automatica delle cinque configurazioni

Per creare tutte le configurazioni e le finestre dei peptidi completi:

```text
python 05_generate_peptide_configs.py --out windows --length 7
```

Il risultato sarà in `pipeline/windows`, con 14 finestre RING e 13 finestre RYBP per ciascuna variante.
