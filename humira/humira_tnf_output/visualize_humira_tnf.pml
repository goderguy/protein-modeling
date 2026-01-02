# PyMOL script for visualizing Humira (adalimumab) - TNF complex
# Using PDB structure 3WD5 (adalimumab Fab bound to TNF-alpha)
# Usage: pymol visualize_humira_tnf.pml

# Clear everything
delete all

# Load the adalimumab-TNF complex structure
load 3WD5.pdb, humira_tnf

# Show the structure
show all

# Get chain information
python
chains = cmd.get_chains("humira_tnf")
print("\n" + "="*70)
print("Humira (Adalimumab) - TNF-alpha Complex")
print("="*70)
print(f"Structure loaded: 3WD5.pdb")
print(f"Number of chains: {len(chains)}")
print(f"Chains: {chains}")
print("="*70)
python end

# Color by chain - typical structure has:
# Chain A, B: TNF-alpha (homodimer)
# Chain H, L: Adalimumab heavy and light chains
python
chains = sorted(cmd.get_chains("humira_tnf"))
print(f"\nColoring chains: {chains}")

# Color TNF chains (typically A and B) in blue/cyan
if 'A' in chains:
    cmd.color("blue", "chain A")
    print("Chain A: Blue (TNF-alpha)")
if 'B' in chains:
    cmd.color("cyan", "chain B")
    print("Chain B: Cyan (TNF-alpha)")

# Color antibody chains (typically H and L) in red/orange
if 'H' in chains:
    cmd.color("red", "chain H")
    print("Chain H: Red (Adalimumab heavy chain)")
if 'L' in chains:
    cmd.color("orange", "chain L")
    print("Chain L: Orange (Adalimumab light chain)")

# Color any other chains
other_chains = [c for c in chains if c not in ['A', 'B', 'H', 'L']]
if other_chains:
    colors = ['green', 'yellow', 'magenta', 'pink']
    for i, chain in enumerate(other_chains):
        color = colors[i % len(colors)]
        cmd.color(color, f"chain {chain}")
        print(f"Chain {chain}: {color.capitalize()}")
python end

# Show as cartoon
show cartoon
hide lines

# Make sure everything is visible
show all

# Center and zoom
center humira_tnf
zoom humira_tnf, 30

# Highlight interface residues
python
chains = sorted(cmd.get_chains("humira_tnf"))
tnf_chains = [c for c in chains if c in ['A', 'B']]
ab_chains = [c for c in chains if c in ['H', 'L']]

if tnf_chains and ab_chains:
    tnf_str = "+".join(tnf_chains)
    ab_str = "+".join(ab_chains)
    
    # Select interface residues
    cmd.select("interface_tnf", f"chain {tnf_str} and (all within 5 of chain {ab_str})")
    cmd.select("interface_ab", f"chain {ab_str} and (all within 5 of chain {tnf_str})")
    
    # Show interface as sticks
    cmd.show("sticks", "interface_tnf")
    cmd.show("sticks", "interface_ab")
    cmd.color("yellow", "interface_tnf")
    cmd.color("green", "interface_ab")
    
    print(f"\nInterface highlighted:")
    print(f"  TNF interface (chains {tnf_str}): Yellow sticks")
    print(f"  Antibody interface (chains {ab_str}): Green sticks")
else:
    print("\nShowing full structure")
python end

# Set a nice viewing angle
set_view (\
     0.5,    0.0,    0.9,\
     0.0,    1.0,    0.0,\
    -0.9,    0.0,    0.5,\
     0.0,    0.0, -100.0,\
    0.0,    0.0,    0.0,\
    50.0,  150.0,  -20.0)

# Refresh display
refresh

print("\n" + "="*70)
print("Visualization Ready!")
print("="*70)
print("\nUseful PyMOL commands:")
print("  show surface          - Show molecular surface")
print("  show sticks           - Show all as sticks")
print("  hide cartoon          - Hide cartoon")
print("  distance dist1, chain A and resi 100, chain H and resi 50")
print("  select contacts, (chain A within 4 of chain H+L)")
print("="*70)
