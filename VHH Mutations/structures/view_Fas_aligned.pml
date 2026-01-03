# Fas Receptor - Aligned to Full Sequence
# Shows crystal structure coverage vs full protein

reinitialize

# Load Fas from 3TJE
load 3TJE_chainF_Fas.pdb, Fas

# Display settings
hide everything
show cartoon, Fas
dss Fas

# Color scheme showing structure coverage:
# - Blue: N-terminal region (residues 39-80)
# - Green: Middle region (81-130) 
# - Red: Missing loop would be 132-140
# - Orange: C-terminal region (141-147)

# Color by position to show what's crystallized
select n_term, resi 39-80
select middle, resi 81-130
select c_term, resi 141-147

color marine, n_term
color forest, middle
color orange, c_term

# Quality settings
set cartoon_fancy_helices, 1
set cartoon_flat_sheets, 1
set cartoon_smooth_loops, 1
set cartoon_sampling, 14

# Background
bg_color white
set antialias, 2

# View
orient Fas
zoom Fas, 5

print ""
print "============================================================"
print "FAS RECEPTOR - 3TJE Chain F"
print "============================================================"
print ""
print "SEQUENCE COVERAGE:"
print "  Full Fas:        335 aa (UniProt P25445)"
print "  Signal peptide:  1-25 (cleaved)"
print "  Extracellular:   26-173"
print "  Transmembrane:   174-190"
print "  Intracellular:   191-335"
print ""
print "3TJE STRUCTURE:"
print "  Crystallized:    39-147 (extracellular domain)"
print "  Missing loop:    132-140 (no electron density)"
print ""
print "COLOR CODE:"
print "  Blue:   N-terminal (39-80)"
print "  Green:  Middle (81-130)"
print "  Orange: C-terminal (141-147)"
print "  Gap:    Residues 132-140 missing"
print "============================================================"

