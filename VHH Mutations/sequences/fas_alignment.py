#!/usr/bin/env python3
"""
Align 3TJE PDB residues to full Fas receptor sequence
Shows which residues are present in the crystal structure
"""

# Full Fas receptor sequence (UniProt P25445)
fas_full = """MLGIWTLLPLVLTSVARLSSKSVNAQVTDINSKGLELRKTVTTVETQNLEGLHHDGQFCH
KPCPPGERKARDCTVNGDEPDCVPCQEGKEYTDKAHFSSKCRRCRLCDEGHGLEVEINCT
RTQNTKCRCKPNFFCNSTVCEHCDPCTKCEHGIIKECTLTSNTKCKEEGSRSNLGWLCLL
LLPIPLIVWVKRKEVQKTCRKHRKENQGSHESPTLNPETVAINLSDVDLSKYITTIAGVM
TLSQVKGFVRKNGVNEAKIDEIKNDNVQDTAEQKVQLLRNWHQLHGKKEAYDTLIKDLKK
ANLCTLAEKIQTIILKDITSDSENSNFRNEIQSLV"""

fas_full = fas_full.replace('\n', '')

# Residues present in 3TJE Chain F (from PDB analysis)
pdb_start = 39
pdb_end = 147
missing_residues = list(range(132, 141))  # Gap: 132-140

print("=" * 80)
print("FAS RECEPTOR SEQUENCE ALIGNMENT")
print("Full sequence: UniProt P25445 (335 aa)")
print("Crystal structure: PDB 3TJE Chain F")
print("=" * 80)
print()

# Domain annotations
print("DOMAIN STRUCTURE:")
print("-" * 50)
print(f"  Signal peptide:      1-25   (cleaved)")
print(f"  Extracellular:      26-173  (binds ligands)")
print(f"  Transmembrane:     174-190")
print(f"  Intracellular:     191-335  (death domain)")
print()
print(f"PDB 3TJE covers:      {pdb_start}-{pdb_end} (extracellular domain)")
print(f"Missing loop:        132-140 (9 residues, no electron density)")
print()

# Create annotated alignment
print("SEQUENCE ALIGNMENT:")
print("-" * 80)
print()
print("Legend: [X] = in PDB | [ ] = not in PDB | [-] = missing loop in PDB")
print()

# Print in rows of 50
for row_start in range(0, len(fas_full), 50):
    row_end = min(row_start + 50, len(fas_full))
    
    # Position numbers
    pos_line = f"{row_start+1:>5}  "
    for i in range(row_start, row_end):
        if (i+1) % 10 == 0:
            pos_line += f"{i+1:<10}"[-1]
        else:
            pos_line += " "
    print(pos_line)
    
    # Sequence line
    seq_line = "       "
    for i in range(row_start, row_end):
        seq_line += fas_full[i]
    print(seq_line)
    
    # Coverage line
    cov_line = "       "
    for i in range(row_start, row_end):
        pos = i + 1  # 1-indexed
        if pos >= pdb_start and pos <= pdb_end:
            if pos in missing_residues:
                cov_line += "-"  # Missing loop
            else:
                cov_line += "█"  # In PDB
        else:
            cov_line += "·"  # Not in PDB
    print(cov_line)
    print()

# Summary
print("=" * 80)
print("SUMMARY:")
print(f"  Total Fas length:        {len(fas_full)} aa")
print(f"  Residues in 3TJE:        {pdb_end - pdb_start + 1 - len(missing_residues)} aa")
print(f"  Extracellular coverage:  {pdb_start}-{pdb_end} (with gap at 132-140)")
print()

# Extract just the extracellular domain sequence for docking
ecd_start = 26
ecd_end = 173
ecd_sequence = fas_full[ecd_start-1:ecd_end]
print(f"EXTRACELLULAR DOMAIN SEQUENCE ({ecd_start}-{ecd_end}):")
print("-" * 80)
print(ecd_sequence)
print()

# Save ECD sequence to file
with open('Fas_ECD_26-173.fasta', 'w') as f:
    f.write(f">Fas_ECD_human_26-173\n")
    for i in range(0, len(ecd_sequence), 60):
        f.write(ecd_sequence[i:i+60] + "\n")
print("Saved: Fas_ECD_26-173.fasta")
print("=" * 80)

