#!/usr/bin/env python
"""
PyMOL script to load and visualize Humira-TNF complex structures.

This script can be run directly in PyMOL:
    pymol load_humira_tnf_pymol.py

Or loaded from within PyMOL:
    run load_humira_tnf_pymol.py
"""

import os
from pymol import cmd

def load_humira_tnf(complex_pdb="humira_tnf_output/humira_tnf_refined.pdb"):
    """
    Load and visualize Humira-TNF complex in PyMOL.
    
    Args:
        complex_pdb: Path to the PDB file (default: output from modeling script)
    """
    
    # Check if file exists
    if not os.path.exists(complex_pdb):
        print(f"ERROR: File not found: {complex_pdb}")
        print("Please run humira_tnf_modeling.py first or specify the correct path.")
        return
    
    # Load structure
    print(f"Loading {complex_pdb}...")
    cmd.load(complex_pdb, "humira_tnf")
    
    # Color by chain
    # Typically: Chain A = TNF-alpha, Chains B/C = Humira (heavy/light)
    cmd.color("blue", "chain A")  # TNF-alpha
    cmd.color("red", "chain B")   # Humira heavy chain
    cmd.color("orange", "chain C")  # Humira light chain
    
    # If chain C doesn't exist, try other chain IDs
    if cmd.count_atoms("chain C") == 0:
        # Try to identify chains automatically
        chains = cmd.get_chains("humira_tnf")
        print(f"Found chains: {chains}")
        if len(chains) >= 2:
            cmd.color("red", f"chain {chains[1]}")
            if len(chains) >= 3:
                cmd.color("orange", f"chain {chains[2]}")
    
    # Show as cartoon
    cmd.show("cartoon")
    cmd.hide("lines")
    
    # Show interface residues as sticks
    print("Highlighting interface residues...")
    cmd.select("interface_tnf", "chain A and (all within 5 of (chain B or chain C))")
    cmd.select("interface_humira", "(chain B or chain C) and (all within 5 of chain A)")
    
    cmd.show("sticks", "interface_tnf")
    cmd.show("sticks", "interface_humira")
    cmd.color("yellow", "interface_tnf")
    cmd.color("green", "interface_humira")
    
    # Center and zoom
    cmd.center("humira_tnf")
    cmd.zoom("humira_tnf", 30)
    
    # Create a nice view
    cmd.set_view([
        0.5,    0.0,    0.9,
        0.0,    1.0,    0.0,
        -0.9,    0.0,    0.5,
        0.0,    0.0, -100.0,
        0.0,    0.0,    0.0,
        50.0,  150.0,  -20.0
    ])
    
    print("\n=== Visualization Commands ===")
    print("To show interface contacts:")
    print("  select contacts, (chain A within 4 of (chain B or chain C))")
    print("  show sticks, contacts")
    print("\nTo measure distances:")
    print("  distance dist1, chain A and resi X, chain B and resi Y")
    print("\nTo show hydrogen bonds:")
    print("  show dashes, (chain A within 3.5 of (chain B or chain C))")
    print("\nTo show surface:")
    print("  show surface")
    print("\nTo save image:")
    print("  png humira_tnf_complex.png, width=2000, height=2000, dpi=300")
    
    return "humira_tnf"


# Auto-run if executed directly
if __name__ == "__main__":
    import sys
    
    # Check for command line argument
    if len(sys.argv) > 1:
        pdb_file = sys.argv[1]
    else:
        # Try to find the output file
        possible_paths = [
            "humira_tnf_output/humira_tnf_refined.pdb",
            "humira_tnf_output/humira_tnf_complex.pdb",
            "humira_tnf_refined.pdb",
            "humira_tnf_complex.pdb"
        ]
        
        pdb_file = None
        for path in possible_paths:
            if os.path.exists(path):
                pdb_file = path
                break
        
        if not pdb_file:
            print("ERROR: Could not find PDB file.")
            print("Usage: pymol load_humira_tnf_pymol.py [path_to_pdb_file]")
            sys.exit(1)
    
    load_humira_tnf(pdb_file)

