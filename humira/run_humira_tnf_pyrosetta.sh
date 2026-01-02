#!/bin/bash
# Script to run humira_tnf_modeling.py with proper PyRosetta environment

# Get the directory of this script
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROSETTA_DIR="$SCRIPT_DIR/../rosetta-main"

# Set Rosetta database path
ROSETTA_DB="$ROSETTA_DIR/database"

# Check if database exists
if [ ! -d "$ROSETTA_DB" ]; then
    echo "ERROR: Rosetta database not found at: $ROSETTA_DB"
    exit 1
fi

# Set environment variables
export ROSETTA3_DB="$ROSETTA_DB"

# Test PyRosetta import
python3 -c "import pyrosetta" 2>/dev/null
if [ $? -ne 0 ]; then
    echo "ERROR: PyRosetta is not installed or cannot be imported."
    echo "Please install PyRosetta first."
    exit 1
fi

# Change to script directory
cd "$SCRIPT_DIR"

# Run the script with all arguments passed through
echo "Using PyRosetta from: $PYROSETTA_BUILD_DIR"
echo "Using Rosetta database from: $ROSETTA_DB"
echo ""

python3 humira_tnf_modeling.py "$@"

