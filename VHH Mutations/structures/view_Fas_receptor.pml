# Fas Receptor (CD95) Visualization - Chain F from 3TJE
# Extracellular domain only

reinitialize

# Load Fas receptor (Chain F only)
load 3TJE_chainF_Fas.pdb, Fas

# Clean cartoon display
hide everything
show cartoon, Fas

# Assign secondary structure
dss Fas

# Color by rainbow N->C
spectrum count, rainbow_rev, Fas

# Quality settings
set cartoon_fancy_helices, 1
set cartoon_flat_sheets, 1
set cartoon_smooth_loops, 1
set cartoon_sampling, 14

# Clean background
bg_color white
set antialias, 2

# Optimal view
orient Fas
zoom Fas, 5

print ""
print "=========================================="
print "Fas Receptor (CD95) - Extracellular Domain"
print "Source: PDB 3TJE, Chain F"
print "=========================================="
print ""

