# 3E12 VHH + Fas Receptor Complex Visualization
reinitialize

# Load structure
load 3E12_Fas_ECD_complex.cif, complex

# Setup
hide everything
dss complex
show cartoon, complex

# Color by chain
color skyblue, chain A
color salmon, chain B

# Highlight interface
select interface_fas, chain A and (chain B around 5)
select interface_vhh, chain B and (chain A around 5)
show sticks, interface_fas or interface_vhh
color yellow, interface_fas
color orange, interface_vhh

# Quality settings
set cartoon_fancy_helices, 1
set cartoon_flat_sheets, 1
set antialias, 2
bg_color white

# Orient
orient complex
zoom complex, 5

print "Structure loaded - see metrics image for confidence scores"
