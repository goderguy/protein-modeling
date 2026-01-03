# 3TJE Full Complex: Fas Receptor + Fab E09
# Shows how antibody binds to Fas

reinitialize

# Load full structure
load 3TJE_full.pdb, complex

# Clean display
hide everything
show cartoon, complex

# Assign secondary structure
dss complex

# Color by chain
color marine, chain F      # Fas receptor - blue
color firebrick, chain H   # Fab heavy chain - red
color orange, chain L      # Fab light chain - orange

# Quality settings
set cartoon_fancy_helices, 1
set cartoon_flat_sheets, 1
set cartoon_smooth_loops, 1
set cartoon_sampling, 14

# Background
bg_color white
set antialias, 2

# Center on complex
orient complex
zoom complex, 5

print ""
print "============================================"
print "3TJE: Fas Receptor + Fab E09 Complex"
print "============================================"
print "Chain F (Blue):   Fas receptor (CD95)"
print "Chain H (Red):    Fab E09 Heavy chain"
print "Chain L (Orange): Fab E09 Light chain"
print "============================================"
print ""
print "Commands:"
print "  hide cartoon, chain H+L  # Hide Fab, show Fas only"
print "  show surface, chain F    # Show Fas surface"
print ""

