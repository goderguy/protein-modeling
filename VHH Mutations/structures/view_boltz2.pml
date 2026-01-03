# 3E12 VHH - Boltz-2 Prediction Visualization
reinitialize

# Load Boltz-2 mmCIF structure (93.8% confidence)
load 3E12_boltz2.cif, vhh

# Clean ribbon display
hide everything
show cartoon, vhh

# Assign secondary structure
dss vhh

# Rainbow coloring N->C terminus  
spectrum count, rainbow_rev, vhh

# High quality cartoon
set cartoon_fancy_helices, 1
set cartoon_flat_sheets, 1
set cartoon_smooth_loops, 1
set cartoon_sampling, 14

# Clean look
bg_color white
set antialias, 2
set ray_shadows, 0

# Optimal view
orient vhh
zoom vhh, 5

print ""
print "=== 3E12 VHH (Boltz-2, 93.8% confidence) ==="
print ""

