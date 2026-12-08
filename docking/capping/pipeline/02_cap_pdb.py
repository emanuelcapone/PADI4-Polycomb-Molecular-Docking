"""Apply ACE and NH2/NHE capping to terminal artificial glycines."""
from pathlib import Path
import argparse

def main():
    p = argparse.ArgumentParser()
    p.add_argument('peptide', nargs='?', help='Cartella del peptide, ad esempio 01_RING1wt')
    p.add_argument('dst', nargs='?')
    p.add_argument('--input-dir', default='../v01')
    p.add_argument('--output-dir', default='../v02')
    p.add_argument('--c-terminal', choices=['NH2','NHE'], default='NHE')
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
        jobs = [(f, dst_dir / f.name.replace('_v01', '_v02')) for f in files]
    for src, dst in jobs:
        lines = src.read_text(encoding='utf-8').splitlines(True)
        _cap(lines, dst, a.c_terminal)

def _cap(lines, dst, c_terminal):
    atoms = [x for x in lines if x.startswith(('ATOM  ','HETATM'))]
    residues = []
    for x in atoms:
        key = (x[21], x[22:26], x[26])
        if key not in residues: residues.append(key)
    if len(residues) < 3 or atoms[0][17:20].strip() != 'GLY' or atoms[-1][17:20].strip() != 'GLY':
        raise SystemExit('Attesi due Gly artificiali terminali (G-peptide-G).')
    first, last = residues[0], residues[-1]; out = []
    for x in lines:
        if not x.startswith(('ATOM  ','HETATM')): out.append(x); continue
        key = (x[21], x[22:26], x[26]); name = x[12:16].strip()
        if key == first:
            if name not in {'C','O','CA'}: continue
            x = x[:17] + 'ACE' + x[20:]
            if name == 'CA':
                x = x[:12] + ' CH3' + x[16:]
        elif key == last:
            if name != 'N': continue
            x = x[:17] + f'{c_terminal:>3}' + x[20:]
        out.append(x)
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(''.join(out), encoding='utf-8')

if __name__ == '__main__': main()
