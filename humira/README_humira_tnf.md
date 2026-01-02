# Humira-TNF Interaction Modeling with PyRosetta

This directory contains scripts to model the interactions between Humira (adalimumab) and TNF-alpha using PyRosetta, and visualize the results in PyMOL.

## Files

- `humira_tnf_modeling.py` - Main PyRosetta script for modeling and refinement
- `load_humira_tnf_pymol.py` - PyMOL script for visualization
- `README_humira_tnf.md` - This file

## Requirements

1. **PyRosetta** - Must be installed and in your Python path
2. **PyMOL** - For visualization (optional but recommended)
3. **Python packages**: `requests`, `pathlib`

## Usage

### Step 1: Run PyRosetta Modeling

```bash
python humira_tnf_modeling.py
```

This will:
- Download the PDB structure (default: 1F9L - adalimumab-TNF complex)
- Perform docking and refinement
- Analyze the interface
- Generate output files in `humira_tnf_output/`

#### Command Line Options

```bash
python humira_tnf_modeling.py \
    --pdb_humira 1F9L \          # PDB ID for Humira/complex
    --pdb_tnf 1TNF \              # Optional: separate TNF PDB ID
    --output_dir humira_tnf_output \  # Output directory
    --n_structures 10 \           # Number of docking structures
    --skip_docking                 # Skip docking, only refine
```

### Step 2: Visualize in PyMOL

#### Option A: Use the generated PyMOL script

After running the modeling script, a PyMOL script will be generated:

```bash
pymol humira_tnf_output/visualize_humira_tnf.pml
```

#### Option B: Use the standalone PyMOL script

```bash
pymol load_humira_tnf_pymol.py
```

Or from within PyMOL:

```python
run load_humira_tnf_pymol.py
```

#### Option C: Manual PyMOL commands

```python
# Load the structure
load humira_tnf_output/humira_tnf_refined.pdb

# Color by chain
color blue, chain A    # TNF-alpha
color red, chain B     # Humira heavy chain
color orange, chain C  # Humira light chain

# Show as cartoon
show cartoon
hide lines

# Highlight interface
select interface_tnf, chain A and (all within 5 of chain B+C)
select interface_humira, chain B+C and (all within 5 of chain A)
show sticks, interface_tnf
show sticks, interface_humira
color yellow, interface_tnf
color green, interface_humira

# Center and zoom
center all
zoom all, 30
```

## Output Files

The script generates several files in the output directory:

- `humira_tnf_complex.pdb` - Initial complex structure
- `humira_tnf_docked.pdb` - Docked structure (if docking performed)
- `humira_tnf_refined.pdb` - Refined structure (recommended for visualization)
- `interface_analysis.txt` - Interface analysis metrics
- `visualize_humira_tnf.pml` - PyMOL visualization script

## Interface Analysis

The script calculates several interface metrics:

- **Interface dG** - Binding energy (REU)
- **Interface dSASA** - Change in solvent accessible surface area (Å²)
- **Shape Complementarity** - Geometric complementarity score (0-1)
- **Interface H-bonds** - Number of hydrogen bonds
- **PackStat** - Packing quality score (0-1)
- **dG/dSASA ratio** - Normalized binding energy

## Troubleshooting

### PyRosetta not found
```
ERROR: PyRosetta is not installed or not in your Python path.
```

**Solution**: Install PyRosetta following the official instructions at https://www.pyrosetta.org/

### PDB download fails
```
ERROR: Could not download [PDB_ID]
```

**Solution**: 
- Check your internet connection
- Verify the PDB ID is correct
- Try downloading manually from https://www.rcsb.org/

### Chain identification issues
```
Warning: Could not identify chains.
```

**Solution**: The script may need adjustment for your specific PDB structure. Check the chain IDs in your PDB file and modify the `tnf_chain` and `humira_chains` parameters.

## Example Workflow

```bash
# 1. Run modeling
python humira_tnf_modeling.py --n_structures 20

# 2. Visualize in PyMOL
pymol humira_tnf_output/visualize_humira_tnf.pml

# 3. In PyMOL, you can:
#    - Rotate and zoom to explore the interface
#    - Measure distances between specific residues
#    - Show hydrogen bonds
#    - Create publication-quality images
```

## Notes

- The default PDB structure (1F9L) is the adalimumab-TNF complex crystal structure
- Docking is optional if you already have a complex structure
- The refinement step improves the interface geometry
- Interface analysis provides quantitative metrics for binding assessment

## References

- Humira (adalimumab) is a monoclonal antibody that targets TNF-alpha
- PDB structure 1F9L: Adalimumab-TNF-alpha complex
- PyRosetta documentation: https://www.pyrosetta.org/documentation
- PyMOL documentation: https://pymol.org/

