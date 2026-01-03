# Clean 3E12 VHH Visualization
reinitialize

# Try ESMFold PDB (typically cleaner format)
load 3E12.pdb, vhh

# Clean display
hide everything
show cartoon, vhh

# Calculate secondary structure
dss vhh

# Rainbow coloring N->C terminus
spectrum count, rainbow_rev, vhh

# Quality settings
set cartoon_fancy_helices, 1
set cartoon_flat_sheets, 1
set cartoon_smooth_loops, 1
set cartoon_sampling, 14

# White background
bg_color white
set antialias, 2

# Center view
orient vhh
zoom vhh, 5

print "Loaded 3E12 (ESMFold)"

