"""Generate G+window+G sequences and a tab-separated manifest."""
from pathlib import Path
import argparse, csv, re

def main():
    p = argparse.ArgumentParser()
    p.add_argument('--config', default='config.yaml')
    p.add_argument('--out', default='generated')
    a = p.parse_args()
    text = Path(a.config).read_text(encoding='utf-8')
    m = re.search(r'^window_length:\s*(\d+)\s*$', text, re.M)
    if not m: raise SystemExit('window_length non trovato')
    n = int(m.group(1)); rows = []
    current = None
    for line in text.splitlines():
        cm = re.match(r'^  ([A-Za-z0-9_]+):\s*$', line)
        if cm: current = cm.group(1); continue
        sm = re.match(r'^    sequence:\s*([A-Z]+)\s*$', line)
        if not sm or current is None or sm.group(1).startswith('REPLACE_'): continue
        seq = sm.group(1); folder = Path(a.out) / current; folder.mkdir(parents=True, exist_ok=True)
        for start in range(len(seq) - n + 1):
            window = seq[start:start+n]; ident = f'{current}_W{start+1:02d}'; chim = 'G'+window+'G'
            (folder / f'{ident}.seq').write_text(chim+'\n', encoding='utf-8')
            rows.append([ident, current, start+1, start+n, window, chim])
    if not rows: raise SystemExit('Nessuna sequenza valida trovata in config.yaml')
    with (Path(a.out)/'manifest.tsv').open('w', newline='', encoding='utf-8') as f:
        csv.writer(f, delimiter='\t').writerows([['id','construct','start','end','window','chimera_sequence'], *rows])

if __name__ == '__main__': main()
