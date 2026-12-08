"""Create an inventory of complete peptide ligands already present in ligands/."""
from pathlib import Path
import argparse, csv

def residues(path):
    result = []
    inside = False
    for line in path.read_text(encoding='utf-8', errors='replace').splitlines():
        if line.startswith('@<TRIPOS>ATOM'):
            inside = True; continue
        if inside and line.startswith('@<TRIPOS>'):
            break
        if inside:
            fields = line.split()
            if len(fields) >= 8:
                key = fields[6]
                if not result or result[-1][0] != key:
                    result.append((key, fields[7]))
    return result

def main():
    p = argparse.ArgumentParser(); p.add_argument('--ligands', default='../ligands'); p.add_argument('--out', default='ligand_inventory.tsv'); a = p.parse_args()
    rows = []
    for path in sorted(Path(a.ligands).glob('*.mol2')):
        rs = residues(path)
        internal = [name for _, name in rs if not name.startswith(('ACE','NHE','NH2'))]
        rows.append([path.name, len(internal), '-'.join(internal), ','.join(name for _, name in rs if name.startswith('CIT'))])
    with Path(a.out).open('w', newline='', encoding='utf-8') as f:
        csv.writer(f, delimiter='\t').writerows([['file','residue_count','sequence_residue_names','citrullinated_residues'], *rows])
    print(f'Creato {a.out}: {len(rows)} ligandi')

if __name__ == '__main__': main()
