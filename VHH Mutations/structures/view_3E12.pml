# Clean PyMOL Visualization for 3E12 VHH
# Simple, elegant ribbon representation

# Start fresh
reinitialize

# Load the mmCIF file (better formatting from Boltz-2)
load 3E12_boltz2.cif, vhh

# Basic setup
hide everything
show cartoon, vhh

# Assign secondary structure
dss vhh

# Simple, clean coloring - rainbow from N to C terminus
spectrum count, rainbow_rev, vhh

# High quality cartoon settings
set cartoon_fancy_helices, 1
set cartoon_flat_sheets, 1  
set cartoon_smooth_loops, 1
set cartoon_sampling, 14
set cartoon_loop_radius, 0.2
set cartoon_oval_length, 1.2
set cartoon_rect_length, 1.4

# Clean background
bg_color white

# Good lighting
set ray_trace_mode, 1
set antialias, 2

# Center and optimal zoom
orient vhh
zoom vhh, 5

# Done
print "3E12 VHH loaded successfully"

