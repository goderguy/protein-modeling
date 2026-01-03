# 3E12 VHH - Fas Receptor Complex Visualization (Fixed)
reinitialize

# Load mmCIF directly (better format from Boltz-2)
load 3E12_Fas_complex.cif, complex

# Ensure cartoon representation works
hide everything
show cartoon, complex

# Calculate secondary structure
dss complex

# Color by chain
color skyblue, chain A     # Fas receptor - blue
color salmon, chain B      # 3E12 VHH - red/salmon

# High quality cartoon settings
set cartoon_fancy_helices, 1
set cartoon_flat_sheets, 1
set cartoon_smooth_loops, 1
set cartoon_sampling, 14
set cartoon_loop_radius, 0.2
set cartoon_oval_length, 1.2
set cartoon_rect_length, 1.4
set cartoon_tube_radius, 0.2

# Background and quality
bg_color white
set antialias, 2
set ray_shadows, 1

# Center and zoom
orient complex
zoom complex, 5

# Print info
print ""
print "=============================================="
print "3E12 VHH + Fas Receptor Complex (Boltz-2)"
print "=============================================="
print "Chain A (Blue):  Fas Receptor ECD (26-173)"
print "Chain B (Salmon): 3E12 VHH"
print "=============================================="
print ""
print "If structure looks broken, try:"
print "  rebuild"
print "  dss complex"
print "  show cartoon, complex"

