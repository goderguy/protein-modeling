#!/usr/bin/env python3
"""
PyRosetta script to model Humira (adalimumab) interactions with TNF-alpha domain.

This script:
1. Downloads or loads PDB structures for Humira and TNF-alpha
2. Performs docking and refinement using PyRosetta
3. Analyzes the interface
4. Outputs structures compatible with PyMOL visualization

Usage:
    python humira_tnf_modeling.py [--pdb_humira PDB_ID] [--pdb_tnf PDB_ID] [--output_dir OUTPUT]
"""

import os
import sys
import argparse
import requests
from pathlib import Path

try:
    import pyrosetta
    from pyrosetta import *
    from pyrosetta.rosetta import *
    from pyrosetta.rosetta.core.pose import Pose
    from pyrosetta.io import pose_from_pdb
    from pyrosetta.rosetta.protocols.relax import FastRelax
    from pyrosetta.rosetta.protocols.analysis import InterfaceAnalyzerMover
    from pyrosetta.rosetta.core.kinematics import MoveMap
    from pyrosetta.rosetta.core.select.residue_selector import ChainSelector
    from pyrosetta.rosetta.core.scoring import ScoreFunctionFactory
    from pyrosetta.rosetta.core.scoring.dssp import Dssp
except ImportError as e:
    print("ERROR: PyRosetta is not installed or not in your Python path.")
    print(f"Import error: {e}")
    print("Please install PyRosetta first.")
    sys.exit(1)


def download_pdb(pdb_id, output_path):
    """Download a PDB file from RCSB."""
    url = f"https://files.rcsb.org/download/{pdb_id.upper()}.pdb"
    print(f"Downloading {pdb_id} from RCSB...")
    
    try:
        response = requests.get(url, timeout=30)
        response.raise_for_status()
        
        with open(output_path, 'w') as f:
            f.write(response.text)
        print(f"Downloaded {pdb_id} to {output_path}")
        return True
    except Exception as e:
        print(f"Error downloading {pdb_id}: {e}")
        return False


def clean_pdb_for_rosetta(pdb_path):
    """Clean PDB file for PyRosetta compatibility."""
    cleaned_lines = []
    with open(pdb_path, 'r') as f:
        for line in f:
            # Keep ATOM and HETATM lines, TER records, and END
            if line.startswith(('ATOM', 'HETATM', 'TER', 'END')):
                cleaned_lines.append(line)
    
    with open(pdb_path, 'w') as f:
        f.writelines(cleaned_lines)


def extract_chain(pdb_path, chain_id, output_path):
    """Extract a specific chain from a PDB file."""
    with open(pdb_path, 'r') as f:
        lines = f.readlines()
    
    chain_lines = []
    for line in lines:
        if line.startswith('ATOM') or line.startswith('HETATM'):
            if line[21] == chain_id:
                chain_lines.append(line)
        elif line.startswith('TER'):
            # Keep TER records
            chain_lines.append(line)
    
    chain_lines.append('END\n')
    
    with open(output_path, 'w') as f:
        f.writelines(chain_lines)
    
    return output_path


def prepare_structures(humira_pdb, tnf_pdb, output_dir):
    """Prepare and combine Humira and TNF structures."""
    output_dir = Path(output_dir)
    output_dir.mkdir(exist_ok=True)
    
    # Paths for prepared structures
    humira_clean = output_dir / "humira_clean.pdb"
    tnf_clean = output_dir / "tnf_clean.pdb"
    complex_pdb = output_dir / "humira_tnf_complex.pdb"
    
    # Clean PDB files
    clean_pdb_for_rosetta(humira_pdb)
    clean_pdb_for_rosetta(tnf_pdb)
    
    # Load poses
    print("Loading structures into PyRosetta...")
    humira_pose = pose_from_pdb(str(humira_pdb))
    tnf_pose = pose_from_pdb(str(tnf_pdb))
    
    # Save cleaned structures
    humira_pose.dump_pdb(str(humira_clean))
    tnf_pose.dump_pdb(str(tnf_clean))
    
    # Create complex by combining poses
    print("Creating complex structure...")
    complex_pose = Pose()
    complex_pose.assign(humira_pose)
    
    # Append TNF to complex
    for i in range(1, tnf_pose.total_residue() + 1):
        complex_pose.append_residue_by_jump(tnf_pose.residue(i), complex_pose.total_residue())
    
    # Set chain IDs
    # Humira chains (typically H, L for heavy and light chains)
    # TNF chain (typically A)
    # We'll set TNF as chain A and Humira as chains B and C
    pdb_info = complex_pose.pdb_info()
    if pdb_info is None:
        from pyrosetta.rosetta.core.pose import PDBInfo
        pdb_info = PDBInfo(complex_pose)
        complex_pose.pdb_info(pdb_info)
    
    # Rename chains: TNF -> A, Humira heavy -> B, Humira light -> C
    humira_chains = set()
    tnf_chains = set()
    
    for i in range(1, humira_pose.total_residue() + 1):
        humira_chains.add(humira_pose.pdb_info().chain(i))
    
    for i in range(1, tnf_pose.total_residue() + 1):
        tnf_chains.add(tnf_pose.pdb_info().chain(i))
    
    # Set chain IDs in complex
    humira_residues = humira_pose.total_residue()
    chain_counter = 1
    chain_map = {}
    
    # Map TNF chains to A, B, etc.
    for chain in sorted(tnf_chains):
        chain_map[chain] = chr(64 + chain_counter)  # A, B, C...
        chain_counter += 1
    
    # Map Humira chains
    for chain in sorted(humira_chains):
        chain_map[chain] = chr(64 + chain_counter)
        chain_counter += 1
    
    # Apply chain mapping
    for i in range(1, complex_pose.total_residue() + 1):
        if i <= humira_residues:
            old_chain = humira_pose.pdb_info().chain(i)
        else:
            old_chain = tnf_pose.pdb_info().chain(i - humira_residues)
        
        if old_chain in chain_map:
            pdb_info.set_chain(chain_map[old_chain], i)
    
    complex_pose.dump_pdb(str(complex_pdb))
    print(f"Created complex structure: {complex_pdb}")
    
    return str(complex_pdb), str(humira_clean), str(tnf_clean)


def setup_docking(pose, tnf_chain='A', humira_chains=['B', 'C']):
    """Setup docking fold tree for antibody-antigen docking."""
    print("Setting up docking fold tree...")
    
    # Find residues in each chain
    tnf_residues = []
    humira_residues = []
    
    for i in range(1, pose.total_residue() + 1):
        chain = pose.pdb_info().chain(i)
        if chain == tnf_chain:
            tnf_residues.append(i)
        elif chain in humira_chains:
            humira_residues.append(i)
    
    if not tnf_residues or not humira_residues:
        print("Warning: Could not identify chains. Using default fold tree.")
        return False
    
    # Create fold tree: TNF fixed, Humira mobile via jump
    from pyrosetta.rosetta.core.kinematics import FoldTree, Edge
    new_ft = FoldTree()
    
    # Add peptide edges for TNF
    if len(tnf_residues) > 1:
        new_ft.add_edge(1, tnf_residues[-1], Edge.PEPTIDE)
    
    # Add peptide edges for Humira
    if len(humira_residues) > 1:
        new_ft.add_edge(humira_residues[0], humira_residues[-1], Edge.PEPTIDE)
    
    # Add jump between TNF and Humira
    tnf_anchor = tnf_residues[len(tnf_residues) // 2]
    humira_anchor = humira_residues[len(humira_residues) // 2]
    new_ft.add_edge(tnf_anchor, humira_anchor, 1)
    
    pose.fold_tree(new_ft)
    print("Docking fold tree setup complete.")
    return True


def perform_docking(pose, n_structures=10):
    """Perform antibody-antigen docking using rigid body perturbations."""
    print(f"Performing docking with {n_structures} structures...")
    
    # Setup score function
    scorefxn = get_fa_scorefxn()
    
    # Setup movemap - allow movement of antibody chains
    movemap = MoveMap()
    movemap.set_bb(False)  # Keep backbone fixed initially
    movemap.set_chi(True)  # Allow sidechain movement
    movemap.set_jump(True)  # Allow rigid body movement
    
    # Perform docking with random perturbations
    from pyrosetta.rosetta.protocols.rigid import RigidBodyPerturbMover
    
    best_pose = pose.clone()
    best_score = scorefxn(pose)
    print(f"  Initial score: {best_score:.2f}")
    
    for i in range(n_structures):
        test_pose = pose.clone()
        
        # Random rigid body perturbation
        rb_perturb = RigidBodyPerturbMover(1, 3.0, 8.0)  # Jump 1, rotation 3°, translation 8Å
        rb_perturb.apply(test_pose)
        
        # Score
        score = scorefxn(test_pose)
        
        if score < best_score:
            best_score = score
            best_pose = test_pose
            print(f"  Structure {i+1}: New best score = {best_score:.2f}")
    
    return best_pose, best_score


def refine_interface(pose, output_path):
    """Refine the antibody-antigen interface."""
    print("Refining interface...")
    
    # Setup score function
    scorefxn = get_fa_scorefxn()
    
    # Setup movemap - allow movement near interface
    movemap = MoveMap()
    movemap.set_bb(False)
    movemap.set_chi(True)
    movemap.set_jump(True)
    
    # Run FastRelax
    relax = FastRelax()
    relax.set_scorefxn(scorefxn)
    relax.set_movemap(movemap)
    relax.max_iter(200)
    relax.apply(pose)
    
    # Save refined structure
    pose.dump_pdb(str(output_path))
    print(f"Refined structure saved to {output_path}")
    
    return pose


def analyze_interface(pose, tnf_chain='A', humira_chains=['B', 'C']):
    """Analyze the antibody-antigen interface."""
    print("Analyzing interface...")
    
    # First, detect actual chains in the pose
    actual_chains = set()
    for i in range(1, pose.total_residue() + 1):
        actual_chains.add(pose.pdb_info().chain(i))
    actual_chains = sorted(list(actual_chains))
    print(f"Found chains in structure: {actual_chains}")
    
    # Setup interface analyzer
    iam = InterfaceAnalyzerMover()
    
    # Create interface string - try different combinations
    if len(actual_chains) >= 2:
        # Use first chain vs rest, or try A_B format
        interface_str = f"{actual_chains[0]}_{''.join(actual_chains[1:])}"
        print(f"Setting interface: {interface_str}")
        iam.set_interface(interface_str)
    else:
        print("Warning: Not enough chains detected for interface analysis")
        return None, None
    
    scorefxn = get_fa_scorefxn()
    iam.set_scorefunction(scorefxn)
    iam.set_compute_packstat(True)
    iam.set_compute_interface_energy(True)
    iam.set_calc_dSASA(True)
    iam.set_calc_hbond_sasaE(True)
    iam.set_compute_interface_sc(True)
    
    iam.apply(pose)
    
    # Get interface statistics
    interface_data = iam.get_all_data()
    
    print("\n=== Interface Analysis ===")
    print(f"Interface dG: {iam.get_interface_dG():.2f} REU")
    print(f"Interface dSASA: {iam.get_interface_delta_sasa():.2f} Å²")
    print(f"Shape Complementarity: {interface_data.sc_value:.3f}")
    print(f"Interface H-bonds: {interface_data.interface_hbonds}")
    print(f"PackStat: {iam.get_interface_packstat():.3f}")
    print(f"dG/dSASA ratio: {interface_data.dG_dSASA_ratio * 100:.2f}")
    
    return interface_data, iam


def create_pymol_script(output_dir, structures):
    """Create a PyMOL script to visualize the results."""
    pymol_script = output_dir / "visualize_humira_tnf.pml"
    
    script_content = f"""# PyMOL script for visualizing Humira-TNF complex
# Generated by humira_tnf_modeling.py
# Usage: pymol visualize_humira_tnf.pml

# Load structures
load {structures['complex']}, complex
load {structures['refined']}, refined

# Color by chain
color blue, chain A  # TNF-alpha
color red, chain B  # Humira heavy chain
color orange, chain C  # Humira light chain

# Show as cartoon
show cartoon
hide lines

# Show interface residues as sticks
select interface_tnf, chain A and (all within 5 of chain B+C)
select interface_humira, chain B+C and (all within 5 of chain A)
show sticks, interface_tnf
show sticks, interface_humira
color yellow, interface_tnf
color green, interface_humira

# Center and zoom
center complex
zoom complex, 30

# Create a nice view
set_view (\\
     0.5,    0.0,    0.9,\\
     0.0,    1.0,    0.0,\\
    -0.9,    0.0,    0.5,\\
     0.0,    0.0, -100.0,\\
    0.0,    0.0,    0.0,\\
    50.0,  150.0,  -20.0)

# Save image
png {output_dir}/humira_tnf_complex.png, width=2000, height=2000, dpi=300

print("\\n=== Visualization Commands ===")
print("To show interface contacts:")
print("  select contacts, (chain A within 4 of chain B+C)")
print("  show sticks, contacts")
print("\\nTo measure distances:")
print("  distance dist1, chain A and resi X, chain B and resi Y")
print("\\nTo show hydrogen bonds:")
print("  show dashes, (chain A within 3.5 of chain B+C)")
"""
    
    with open(pymol_script, 'w') as f:
        f.write(script_content)
    
    print(f"\nPyMOL script created: {pymol_script}")
    print(f"To visualize, run: pymol {pymol_script}")


def main():
    parser = argparse.ArgumentParser(
        description='Model Humira-TNF interactions using PyRosetta'
    )
    parser.add_argument('--pdb_humira', type=str, default='1F9L',
                       help='PDB ID for Humira (default: 1F9L - adalimumab-TNF complex)')
    parser.add_argument('--pdb_tnf', type=str, default=None,
                       help='PDB ID for TNF-alpha (default: extract from complex)')
    parser.add_argument('--output_dir', type=str, default='humira_tnf_output',
                       help='Output directory (default: humira_tnf_output)')
    parser.add_argument('--n_structures', type=int, default=10,
                       help='Number of docking structures to generate (default: 10)')
    parser.add_argument('--skip_docking', action='store_true',
                       help='Skip docking and only refine existing complex')
    
    args = parser.parse_args()
    
    # Initialize PyRosetta
    print("Initializing PyRosetta...")
    init(extra_options="-ex1 -ex2aro")
    
    # Create output directory
    output_dir = Path(args.output_dir)
    output_dir.mkdir(exist_ok=True)
    
    # Download or use existing PDB files
    humira_pdb = output_dir / f"{args.pdb_humira}.pdb"
    if not humira_pdb.exists():
        if not download_pdb(args.pdb_humira, humira_pdb):
            print(f"ERROR: Could not download {args.pdb_humira}")
            sys.exit(1)
    
    # If using complex structure (1F9L), extract chains
    if args.pdb_tnf is None:
        # Use the complex structure directly
        complex_pdb = str(humira_pdb)
        print(f"Using complex structure: {complex_pdb}")
    else:
        tnf_pdb = output_dir / f"{args.pdb_tnf}.pdb"
        if not tnf_pdb.exists():
            if not download_pdb(args.pdb_tnf, tnf_pdb):
                print(f"ERROR: Could not download {args.pdb_tnf}")
                sys.exit(1)
        
        # Prepare structures
        complex_pdb, _, _ = prepare_structures(humira_pdb, tnf_pdb, output_dir)
    
    # Load complex
    print(f"Loading complex structure: {complex_pdb}")
    pose = pose_from_pdb(complex_pdb)
    
    # Setup docking if not skipping
    if not args.skip_docking:
        if setup_docking(pose):
            pose, score = perform_docking(pose, args.n_structures)
            print(f"Best docking score: {score:.2f}")
            
            # Save docked structure
            docked_pdb = output_dir / "humira_tnf_docked.pdb"
            pose.dump_pdb(str(docked_pdb))
            print(f"Docked structure saved: {docked_pdb}")
        else:
            print("Warning: Docking setup failed. Proceeding with refinement only.")
    
    # Refine interface
    refined_pdb = output_dir / "humira_tnf_refined.pdb"
    refined_pose = refine_interface(pose.clone(), refined_pdb)
    
    # Analyze interface
    interface_data, iam = analyze_interface(refined_pose)
    
    # Save interface analysis
    analysis_file = output_dir / "interface_analysis.txt"
    with open(analysis_file, 'w') as f:
        if interface_data and iam:
            f.write("=== Humira-TNF Interface Analysis ===\n\n")
            f.write(f"Interface dG: {iam.get_interface_dG():.2f} REU\n")
            f.write(f"Interface dSASA: {iam.get_interface_delta_sasa():.2f} Å²\n")
            f.write(f"Shape Complementarity: {interface_data.sc_value:.3f}\n")
            f.write(f"Interface H-bonds: {interface_data.interface_hbonds}\n")
            f.write(f"PackStat: {iam.get_interface_packstat():.3f}\n")
            f.write(f"dG/dSASA ratio: {interface_data.dG_dSASA_ratio * 100:.2f}\n")
        else:
            f.write("=== Humira-TNF Interface Analysis ===\n\n")
            f.write("Interface analysis could not be completed.\n")
            f.write("This may be due to chain identification issues.\n")
    
    print(f"\nInterface analysis saved: {analysis_file}")
    
    # Create PyMOL script
    structures = {
        'complex': complex_pdb,
        'refined': str(refined_pdb)
    }
    create_pymol_script(output_dir, structures)
    
    print("\n=== Summary ===")
    print(f"All output files saved to: {output_dir}")
    print(f"  - Complex structure: {complex_pdb}")
    print(f"  - Refined structure: {refined_pdb}")
    print(f"  - PyMOL script: {output_dir}/visualize_humira_tnf.pml")
    print(f"  - Interface analysis: {analysis_file}")
    print(f"\nTo visualize in PyMOL:")
    print(f"  pymol {output_dir}/visualize_humira_tnf.pml")


if __name__ == '__main__':
    main()

