"""Convert HETATM to ATOM and remove CONECT records."""
from pathlib import Path
import argparse

def main():
    p = argparse.ArgumentParser()
    p.add_argument('peptide', nargs='?', help='Cartella del peptide, ad esempio 01_RING1wt')
    p.add_argument('dst', nargs='?')
    p.add_argument('--input-dir', default='../v03')
    p.add_argument('--output-dir', default='../v04final')
    a = p.parse_args()
    if a.peptide and a.dst:
        jobs = [(Path(a.peptide), Path(a.dst))]
    elif a.dst:
        raise SystemExit('Usa il nome del peptide oppure entrambi i percorsi src e dst.')
    else:
        if not a.peptide: raise SystemExit('Indica il peptide: 01_RING1wt, 02_RING1cit, 03_RYBPwt, 04_RYBPcit53 o 05_RYBPcit56')
        src_dir = Path(a.input_dir) / a.peptide
        dst_dir = Path(a.output_dir) / a.peptide
        dst_dir.mkdir(parents=True, exist_ok=True)
        files = sorted(src_dir.glob('*.pdb'))
        if not files: raise SystemExit(f'Nessun file PDB trovato in {src_dir.resolve()}')
        jobs = [(f, dst_dir / f.name.replace('_v03', '_v04final')) for f in files]
    for src, dst in jobs:
        out = []
        for line in src.read_text(encoding='utf-8').splitlines(True):
            if line.startswith('CONECT'): continue
            out.append('ATOM  '+line[6:] if line.startswith('HETATM') else line)
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_text(''.join(out), encoding='utf-8')

if __name__ == '__main__': main()
