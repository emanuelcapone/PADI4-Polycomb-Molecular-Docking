"""Create CIT v01 files for the two RYBP citrullinated variants.

Input files are v01 models built with ARG as a placeholder. Only windows
that contain the target citrullinated residue are processed.
"""
from pathlib import Path
import argparse, re

TARGETS = {'04_RYBPcit53': 6, '05_RYBPcit56': 9}  # 1-based internal positions

def convert(src, dst, internal_target):
    m = re.search(r'_W(\d+)', src.stem, re.I)
    if not m: raise SystemExit(f'Nome file senza _Wnn: {src.name}')
    w = int(m.group(1))
    local = internal_target - w + 1
    if local < 1 or local > 7:
        raise SystemExit(f'{src.name}: la finestra non contiene la posizione CIT prevista.')
    target = local + 1  # artificial Gly is residue 1
    lines = src.read_text(encoding='utf-8').splitlines(True)
    target_key = None
    for x in lines:
        if x.startswith(('ATOM  ','HETATM')) and x[17:20].strip() == 'ARG' and x[22:26].strip() == str(target):
            target_key = (x[21], x[22:26], x[26]); break
    if target_key is None: raise SystemExit(f'{src.name}: ARG residuo {target} non trovato.')
    out=[]; serials={}; kept_h=False
    for x in lines:
        if x.startswith('SEQRES'):
            fields=x.split(); idx=4+local-1
            if idx < len(fields) and fields[idx] == 'ARG': fields[idx]='CIT'
            x=f'SEQRES   1 {fields[2]:1s}{int(fields[3]):4d}  '+' '.join(fields[4:])+'\n'
            out.append(x); continue
        if not x.startswith(('ATOM  ','HETATM')):
            out.append(x); continue
        key=(x[21],x[22:26],x[26]); name=x[12:16].strip()
        if key != target_key:
            out.append(x); continue
        if name == 'NH2':
            x=x[:12]+' OH2'+x[16:]; x=x[:17]+'CIT'+x[20:]
            x=x[:76]+' O'+x[78:] if len(x)>=78 else x
            serials['OH2']=int(x[6:11]); out.append(x); continue
        if name in {'HH21','HH22'}:
            if kept_h: continue
            x=x[:12]+'  HH2'+x[16:]; x=x[:17]+'CIT'+x[20:]; kept_h=True; out.append(x); continue
        x=x[:17]+'CIT'+x[20:]
        if name in {'CB','CG','CD','NE','CZ','NH1'}: serials[name]=int(x[6:11])
        out.append(x)
    if set(serials) != {'CB','CG','CD','NE','CZ','NH1','OH2'}:
        raise SystemExit(f'{src.name}: atomi CIT incompleti: {sorted(serials)}')
    bonds=[('CB','CG'),('CG','CD'),('CD','NE'),('NE','CZ'),('CZ','NH1'),('CZ','OH2')]
    pos=next((i for i,l in enumerate(out) if l.startswith(('TER','END'))),len(out))
    out[pos:pos]=[f'CONECT{serials[a]:5d}{serials[b]:5d}\n' for a,b in bonds]
    dst.parent.mkdir(parents=True,exist_ok=True); dst.write_text(''.join(out),encoding='utf-8')

def main():
    p=argparse.ArgumentParser(); p.add_argument('peptide',choices=sorted(TARGETS)); p.add_argument('--input-dir'); p.add_argument('--output-dir'); a=p.parse_args()
    root=Path(__file__).parent
    src=Path(a.input_dir) if a.input_dir else root.parent/'v01'/a.peptide
    dst=Path(a.output_dir) if a.output_dir else root.parent/'v01_cit'/a.peptide
    target=TARGETS[a.peptide]; files=[]
    for f in sorted(src.glob('*.pdb')):
        m=re.search(r'_W(\d+)',f.stem,re.I)
        if m and 1 <= target-int(m.group(1))+1 <= 7: files.append(f)
    if not files: raise SystemExit(f'Nessuna finestra citrullinata trovata in {src.resolve()}')
    for f in files: convert(f,dst/f.name.replace('_v01','_CIT_v01'),target)
    print(f'Creati {len(files)} file CIT in {dst.resolve()}')

if __name__=='__main__': main()
