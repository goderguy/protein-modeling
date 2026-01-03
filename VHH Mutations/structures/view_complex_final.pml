# ============================================================
# PyMOL Visualization Script
# 3E12 VHH + Fas Receptor Complex (Boltz-2 Prediction)
# ============================================================

# Clear everything and start fresh
reinitialize

# ------------------------------------------------------------
# STEP 1: Load the structure
# ------------------------------------------------------------
load 3E12_Fas_complex_step5.cif, complex
print "Loaded structure: 3E12_Fas_complex_step5.cif"

# ------------------------------------------------------------
# STEP 2: Calculate secondary structure
# ------------------------------------------------------------
# dss = Define Secondary Structure (helices, sheets, loops)
dss complex
print "Calculated secondary structure"

# ------------------------------------------------------------
# STEP 3: Set up representation
# ------------------------------------------------------------
# Hide everything first
hide everything

# Show cartoon (ribbon) representation
show cartoon, complex
print "Showing cartoon representation"

# ------------------------------------------------------------
# STEP 4: Color by chain
# ------------------------------------------------------------
# Chain A = Fas Receptor (skyblue)
# Chain B = 3E12 VHH (salmon/coral)
color skyblue, chain A
color salmon, chain B
print "Colored chains: A=skyblue, B=salmon"

# ------------------------------------------------------------
# STEP 5: Highlight binding interface
# ------------------------------------------------------------
# Select residues within 5 Angstroms of the other chain
select interface_fas, chain A and (chain B around 5)
select interface_vhh, chain B and (chain A around 5)

# Show interface as sticks and color differently
show sticks, interface_fas or interface_vhh
color yellow, interface_fas
color orange, interface_vhh
print "Highlighted interface residues"

# ------------------------------------------------------------
# STEP 6: Quality settings
# ------------------------------------------------------------
# Fancy helices and sheets
set cartoon_fancy_helices, 1
set cartoon_flat_sheets, 1
set cartoon_smooth_loops, 1
set cartoon_sampling, 14

# Anti-aliasing
set antialias, 2

# White background
bg_color white

# ------------------------------------------------------------
# STEP 7: Orient and zoom
# ------------------------------------------------------------
orient complex
zoom complex, 5

# ------------------------------------------------------------
# SUMMARY
# ------------------------------------------------------------
print ""
print "=============================================="
print "3E12 VHH + Fas Receptor Complex"
print "=============================================="
print "Chain A (Skyblue):  Fas Receptor ECD (148 aa)"
print "Chain B (Salmon):   3E12 VHH (114 aa)"
print "Interface (Yellow/Orange): Binding residues"
print "=============================================="
print ""
print "Commands you can try:"
print "  rotate y, 90      - Rotate view"
print "  zoom interface_*  - Zoom to interface"
print "  ray 2000, 2000    - Render high-quality image"
print "=============================================="
