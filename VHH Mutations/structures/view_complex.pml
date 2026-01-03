# 3E12 VHH - Fas Receptor Complex Visualization
reinitialize

# Load complex
load 3E12_Fas_complex.pdb, complex

# Display
hide everything
show cartoon, complex
dss complex

# Color by chain
color marine, chain A      # Fas receptor - blue
color firebrick, chain B   # 3E12 VHH - red

# Quality
set cartoon_fancy_helices, 1
set cartoon_flat_sheets, 1
set cartoon_smooth_loops, 1

# Interface residues
select interface_fas, chain A and (chain B around 5)
select interface_vhh, chain B and (chain A around 5)
show sticks, interface_fas
show sticks, interface_vhh
color yellow, interface_fas
color orange, interface_vhh

# Background
bg_color white
set antialias, 2

# View
orient complex
zoom complex, 5

print ""
print "============================================"
print "3E12 VHH - Fas Receptor Complex"
print "============================================"
print "Chain A (Blue):  Fas Receptor ECD"
print "Chain B (Red):   3E12 VHH"
print "Yellow/Orange:   Interface residues"
print "============================================"
