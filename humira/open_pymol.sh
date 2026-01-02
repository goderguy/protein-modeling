#!/bin/bash
# Quick launcher for PyMOL visualization of Humira-TNF complex

cd "$(dirname "$0")/humira_tnf_output"

# Check if PyMOL exists
if [ -d "/Applications/PyMOL.app" ]; then
    echo "Opening PyMOL with Humira-TNF visualization..."
    /Applications/PyMOL.app/Contents/MacOS/PyMOL visualize_humira_tnf.pml
elif command -v pymol &> /dev/null; then
    echo "Opening PyMOL with Humira-TNF visualization..."
    pymol visualize_humira_tnf.pml
else
    echo "PyMOL not found. Please install PyMOL or open manually:"
    echo "  cd humira_tnf_output"
    echo "  pymol visualize_humira_tnf.pml"
fi


