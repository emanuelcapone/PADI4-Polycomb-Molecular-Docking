"""Generate Chimera-ready sliding-window inputs for the complete ligands.

The output uses three-letter residue names so CIT remains explicit.
"""
from pathlib import Path
import argparse, json, csv

PEPTIDES = {
    '01_RING1wt': ['ASP','GLY','ALA','SER','GLU','ILE','GLU','LEU','VAL','PHE','ARG','PRO','HIS','PRO','THR','LEU','MET','GLU','LYS','ASP'],
    '02_RING1cit': ['ASP','GLY','ALA','SER','GLU','ILE','GLU','LEU','VAL','PHE','CIT','PRO','HIS','PRO','THR','LEU','MET','GLU','LYS','ASP'],
    '03_RYBPwt': ['LYS','GLY','THR','SER','THR','ARG','LYS','PRO','ARG','ILE','ASN','SER','GLN','LEU','VAL','ALA','GLN','GLN','TYR'],
    '04_RYBPcit53': ['LYS','GLY','THR','SER','THR','CIT','LYS','PRO','ARG','ILE','ASN','SER','GLN','LEU','VAL','ALA','GLN','GLN','TYR'],
    '05_RYBPcit56': ['LYS','GLY','THR','SER','THR','ARG','LYS','PRO','CIT','ILE','ASN','SER','GLN','LEU','VAL','ALA','GLN','GLN','TYR'],
}

ONE_LETTER = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}

def main():
    p = argparse.ArgumentParser(); p.add_argument('--out', default='windows'); p.add_argument('--length', type=int, default=7); a = p.parse_args()
    root = Path(a.out); root.mkdir(parents=True, exist_ok=True); rows = []
    for name, seq in PEPTIDES.items():
        folder = root / name; folder.mkdir(exist_ok=True)
        config = {'name': name, 'window_length': a.length, 'residues': seq, 'n_terminal_cap': 'ACE', 'c_terminal_cap': 'NHE'}
        (folder / 'config.json').write_text(json.dumps(config, indent=2)+'\n', encoding='utf-8')
        for i in range(len(seq)-a.length+1):
            window = seq[i:i+a.length]; ident = f'{name}_W{i+1:02d}'
            # Chimera build start expects one-letter codes. CIT is represented by
            # R only as a temporary build placeholder and is flagged in the manifest.
            one_letter = ''.join('R' if r == 'CIT' else ONE_LETTER[r] for r in window)
            chimera = 'G' + one_letter + 'G'
            (folder / f'{ident}.seq').write_text(chimera+'\n', encoding='utf-8')
            cit = [str(i+j+1) for j, r in enumerate(window) if r == 'CIT']
            rows.append([ident, name, i+1, i+a.length, ' '.join(window), ','.join(cit), chimera])
    with (root/'manifest.tsv').open('w', newline='', encoding='utf-8') as f:
        csv.writer(f, delimiter='\t').writerows([['id','peptide','start','end','window','CIT_positions','chimera_sequence'], *rows])
    print(f'Generate {len(rows)} finestre in {root}')

if __name__ == '__main__': main()
