"""Replace the ARG side chain of RING1 citrullinated windows with CIT.

This is intended for v01 PDBs built with ARG as a temporary placeholder.
The backbone and the shared side-chain atoms are retained; ARG's terminal
NH2 is converted to CIT's OH2. The output must be inspected for clashes.
"""
from pathlib import Path
import argparse, re

def target_residue(path):
    m = re.search(r'_W(\d+)', path.stem, re.I)
    if not m: raise SystemExit(f'Nome file senza finestra _Wnn: {path.name}')
    w = int(m.group(1))
    # CIT is internal residue 11 of RING1; residue 1 is the artificial Gly.
    target = 12 - w + 1 if w <= 11 else None
    if target is None or not 5 <= w <= 11:
        raise SystemExit(f'{path.name}: nessun CIT previsto per questa finestra (usare W05-W11).')
    return str(target)

def convert(src, dst):
    target = target_residue(src)
    lines = src.read_text(encoding='utf-8').splitlines(True)
    atoms = [x for x in lines if x.startswith(('ATOM  ','HETATM'))]
    target_key = None
    for x in atoms:
        if x[17:20].strip() == 'ARG' and x[22:26].strip() == target:
            target_key = (x[21], x[22:26], x[26]); break
    if target_key is None:
        raise SystemExit(f'{src.name}: ARG residuo {target} non trovato.')
    out = []
    kept_oh_h = False
    cit_serials = {}
    for x in lines:
        if x.startswith('SEQRES'):
            # Replace the residue token at the target position in SEQRES.
            fields = x.split()
            if len(fields) >= 5:
                residue_index = int(target) - 1
                if residue_index < len(fields) - 4 and fields[4 + residue_index] == 'ARG':
                    fields[4 + residue_index] = 'CIT'
                    prefix = x[:x.find(fields[4])] if fields[4] in x else ' '.join(fields[:4]) + ' '
                    # Preserve valid PDB-style spacing sufficiently for ChimeraX.
                    x = f'SEQRES   1 {fields[2]:1s}{int(fields[3]):4d}  ' + ' '.join(fields[4:]) + '\n'
            out.append(x); continue
        if not x.startswith(('ATOM  ','HETATM')):
            out.append(x); continue
        key = (x[21], x[22:26], x[26]); name = x[12:16].strip()
        if key != target_key:
            out.append(x); continue
        if name in {'NH2'}:
            x = x[:12] + ' OH2' + x[16:]
            x = x[:17] + 'CIT' + x[20:]
            x = x[:76] + ' O' + x[78:] if len(x) >= 78 else x
            cit_serials['OH2'] = int(x[6:11])
            out.append(x); continue
        if name in {'HH21','HH22'}:
            if kept_oh_h: continue
            x = x[:12] + '  HH2' + x[16:]
            x = x[:17] + 'CIT' + x[20:]
            kept_oh_h = True; out.append(x); continue
        x = x[:17] + 'CIT' + x[20:]
        if name in {'CB','CG','CD','NE','CZ','NH1'}:
            cit_serials[name] = int(x[6:11])
        out.append(x)
    if set(cit_serials) != {'CB','CG','CD','NE','CZ','NH1','OH2'}:
        raise SystemExit(f'{src.name}: CIT incompleta; atomi trovati: {sorted(cit_serials)}')
    bonds = [('CB','CG'),('CG','CD'),('CD','NE'),('NE','CZ'),('CZ','NH1'),('CZ','OH2')]
    conect = []
    for a, b in bonds:
        conect.append(f'CONECT{cit_serials[a]:5d}{cit_serials[b]:5d}\n')
    insert_at = next((i for i, line in enumerate(out) if line.startswith(('TER','END'))), len(out))
    out[insert_at:insert_at] = conect
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(''.join(out), encoding='utf-8')

def main():
    p = argparse.ArgumentParser()
    p.add_argument('--input-dir', default='../v01/02_RING1cit')
    p.add_argument('--output-dir', default='../v01_cit/02_RING1cit')
    p.add_argument('--output-prefix', default=None, help='Nuovo prefisso file, ad esempio 02_RING1cit')
    a = p.parse_args(); src_dir = Path(a.input_dir); dst_dir = Path(a.output_dir)
    files = sorted(src_dir.glob('*.pdb'))
    if not files: raise SystemExit(f'Nessun PDB trovato in {src_dir.resolve()}')
    for src in files:
        name = src.name.replace('_v01', '_CIT_v01')
        if a.output_prefix:
            name = re.sub(r'^[^_]+(?:_[^_]+)*(_W\d+)', a.output_prefix + r'\1', name, flags=re.I)
        convert(src, dst_dir / name)
    print(f'Creati {len(files)} file CIT in {dst_dir.resolve()}')

if __name__ == '__main__': main()
