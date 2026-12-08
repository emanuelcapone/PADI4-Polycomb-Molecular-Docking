# Configurazioni generate

`05_generate_peptide_configs.py` crea una cartella per ciascun peptide:

- `01_RING1wt`: nessuna citrullina
- `02_RING1cit`: CIT nella posizione 11 della sequenza completa
- `03_RYBPwt`: nessuna citrullina
- `04_RYBPcit53`: CIT nella posizione 6 della sequenza completa
- `05_RYBPcit56`: CIT nella posizione 9 della sequenza completa

Ogni cartella contiene `config.json` e i file `.seq` delle finestre. Il file `.seq` usa il codice a una lettera richiesto da Chimera e contiene la Gly artificiale iniziale e finale, ad esempio:

```text
GDGASEIEG
```

Per le finestre con CIT, il file usa temporaneamente `R` nella posizione citrullinata, perché Chimera non ha un codice standard a una lettera per CIT. Dopo la costruzione, sostituisci quel residuo con il residuo `CIT` già usato nei ligandi completi. Le correzioni manuali degli angoli vicino alle Pro indicate dal professore vanno applicate alle finestre interessate prima del salvataggio `v01`.
