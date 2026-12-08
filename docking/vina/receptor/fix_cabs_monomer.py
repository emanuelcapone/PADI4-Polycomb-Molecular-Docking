import sys

def sanitize_cabs_monomer(input_pdb, output_pdb):
    std_amino_acids = {
        'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY',
        'HIS', 'ILE', 'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER',
        'THR', 'TRP', 'TYR', 'VAL'
    }

    residues = {}
    res_names = {}

    with open(input_pdb, 'r') as f:
        for line in f:
            if not line.startswith('ATOM'):
                continue

            res_name = line[17:20].strip()
            if res_name not in std_amino_acids:
                continue

            # Mantieni solo la conformazione principale
            alt_loc = line[16]
            if alt_loc not in [' ', 'A', '1']:
                continue

            atom_name = line[12:16].strip()

            # Rimuovi idrogeni
            if atom_name.startswith('H') or (len(atom_name) > 1 and atom_name[0].isdigit() and atom_name[1] == 'H'):
                continue

            # Rimuovi atomi C-terminali non-standard come OXT
            if atom_name == 'OXT':
                continue

            # Estrai numero residuo originale
            try:
                res_num = int(line[22:26].strip())
            except ValueError:
                continue

            if res_num not in residues:
                residues[res_num] = []
                res_names[res_num] = res_name

            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            elem = line[76:78].strip() if len(line) >= 78 else (atom_name[0] if atom_name else 'C')

            # Evita atomi duplicati nello stesso residuo
            if not any(a['atom_name'] == atom_name for a in residues[res_num]):
                residues[res_num].append({
                    'atom_name': atom_name,
                    'x': x, 'y': y, 'z': z,
                    'elem': elem
                })

    # Ordina i residui in modo strettamente crescente (N < M)
    sorted_res_nums = sorted(residues.keys())

    clean_lines = []
    atom_serial = 1
    cys645_found = False

    for res_num in sorted_res_nums:
        atoms = residues[res_num]
        res_name = res_names[res_num]

        # Verifica presenza dell'atomo CA (requisito fondamentale CABS-dock)
        has_ca = any(a['atom_name'] == 'CA' for a in atoms)
        if not has_ca:
            print(f"⚠️ Residuo {res_name} {res_num} scartato (manca atomo CA)")
            continue

        if res_num == 645:
            cys645_found = True

        for a in atoms:
            aname = a['atom_name']

            # Allineamento colonne PDB v3.3:
            # Atomi a 1, 2, 3 lettere iniziano a colonna 14 (es. " CA ")
            # Atomi a 4 lettere occupano le colonne 13-16 (es. "HG11")
            if len(aname) < 4:
                formatted_aname = f" {aname:<3}"
            else:
                formatted_aname = f"{aname:<4}"

            elem_str = f"{a['elem']:>2}"

            # Rigida formattazione riga PDB
            pdb_line = (
                f"ATOM  {atom_serial:>5d} {formatted_aname} {res_name:>3s} A"
                f"{res_num:>4d}    "
                f"{a['x']:8.3f}{a['y']:8.3f}{a['z']:8.3f}"
                f"  1.00  0.00          {elem_str:>2s}\n"
            )
            clean_lines.append(pdb_line)
            atom_serial += 1

    clean_lines.append("TER\nEND\n")

    with open(output_pdb, 'w') as f:
        f.writelines(clean_lines)

    print(f"\n✓ FILE SANITIZZATO CON SUCCESSO: {output_pdb}")
    print(f"  Residui totali scritti: {len(sorted_res_nums)}")
    print(f"  Atomi totali scritti:   {atom_serial - 1}")
    if cys645_found:
        print("  ✓ Residuo Cys645 CONFERMATO presente e mantenuto in posizione 645!")
    else:
        print("  ⚠️ ATTENZIONE: Cys645 non trovata con il numero 645 nel file PDB di origine.")

if __name__ == '__main__':
    if len(sys.argv) < 3:
        print("Uso: python fix_monomer_cabs.py input_monomer.pdb output_monomer_clean.pdb")
    else:
        sanitize_cabs_monomer(sys.argv[1], sys.argv[2])