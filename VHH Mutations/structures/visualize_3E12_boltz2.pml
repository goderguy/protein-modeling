# PyMOL Visualization Script for 3E12 VHH (Boltz-2 Prediction)
# Displays structure as ribbon with highlighted secondary structure

# Clear everything
delete all

# Load the Boltz-2 predicted structure
load 3E12_boltz2.pdb, 3E12

# Calculate secondary structure (DSSP-like algorithm)
dss 3E12

# Set up display
hide everything
show cartoon, 3E12

# Color scheme for VHH visualization
# Helices in red, sheets in yellow, loops in green
color forest, ss h    # Helices
color tv_yellow, ss s  # Beta sheets  
color slate, ss l+''   # Loops/coils

# Alternative: Color by secondary structure with rainbow on loops
# set cartoon_discrete_colors, 1
# spectrum count, rainbow, ss l+''

# Highlight CDR regions (based on IMGT numbering from annotation)
# CDR1: residues 27-38 (GFTLEDYA)
# CDR2: residues 56-65 (IDSGGST)
# CDR3: residues 105-117 (NAYRFRDY)

# Note: Boltz-2 numbering starts at 1, so adjust accordingly
select CDR1, resi 23-30
select CDR2, resi 48-54
select CDR3, resi 97-104

# Color CDRs distinctly
color hotpink, CDR1
color orange, CDR2
color firebrick, CDR3

# Show CDR loops as thicker cartoon
set cartoon_loop_radius, 0.3, CDR1
set cartoon_loop_radius, 0.3, CDR2
set cartoon_loop_radius, 0.3, CDR3

# Improve visual quality
set cartoon_fancy_helices, 1
set cartoon_flat_sheets, 1
set cartoon_smooth_loops, 1
set cartoon_tube_radius, 0.2
set cartoon_loop_quality, 10

# Add nice lighting
set ray_shadows, 1
set antialias, 2
set depth_cue, 1
set specular, 0.5

# Background
bg_color white

# Center and zoom
center 3E12
zoom 3E12, 10

# Set a nice viewing angle
set_view (\
     0.866025,   0.000000,   0.500000,\
     0.250000,   0.866025,  -0.433013,\
    -0.433013,   0.500000,   0.750000,\
     0.000000,   0.000000, -120.000000,\
     0.000000,   0.000000,   0.000000,\
    80.000000, 200.000000,  -20.000000 )

# Color by B-factor (confidence) - optional
# spectrum b, blue_white_red, 3E12, minimum=0.5, maximum=1.0

# Print info
print ""
print "============================================"
print "3E12 VHH Structure (Boltz-2 Prediction)"
print "============================================"
print "Secondary structure:"
print "  - Red/Forest: Alpha helices"
print "  - Yellow: Beta sheets"  
print "  - Slate: Loops/coils"
print ""
print "CDR regions highlighted:"
print "  - Pink: CDR1"
print "  - Orange: CDR2"
print "  - Dark Red: CDR3"
print "============================================"
print ""
print "Commands:"
print "  show sticks, CDR1+CDR2+CDR3  # Show CDR sidechains"
print "  spectrum b, blue_white_red   # Color by confidence"
print "  ray 2000, 2000               # Render high-res image"
print ""

# Save a session
# save 3E12_session.pse

