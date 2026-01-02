#!/bin/bash
# Quick script to open PyMOL with the Humira-TNF visualization

cd "$(dirname "$0")"

# Check if PyMOL exists
if [ -d "/Applications/PyMOL.app" ]; then
    echo "Opening PyMOL with Humira-TNF visualization..."
    /Applications/PyMOL.app/Contents/MacOS/PyMOL humira_tnf_output/visualize_humira_tnf.pml
elif command -v pymol &> /dev/null; then
    echo "Opening PyMOL with Humira-TNF visualization..."
    pymol humira_tnf_output/visualize_humira_tnf.pml
else
    echo "PyMOL not found. Please install PyMOL or open the script manually:"
    echo "  pymol humira_tnf_output/visualize_humira_tnf.pml"
    echo ""
    echo "Or load the PDB directly:"
    echo "  pymol humira_tnf_output/1F9L.pdb"
fi

