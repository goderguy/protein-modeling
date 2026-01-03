#!/usr/bin/env python3
"""
Boltz-2 Complex Prediction: 3E12 VHH + Fas Receptor

Predicts the 3D structure of the VHH-Fas complex using NVIDIA's Boltz-2 API.
"""

import json
import os
import sys
import time
from pathlib import Path
import urllib.request
import urllib.error

# NVIDIA API
NVIDIA_API_URL = "https://health.api.nvidia.com/v1/biology/mit/boltz2/predict"

# Sequences
VHH_3E12 = "EVQLVESGGGLVQPGGSLRLSCVVSGFTLEDYAIGWFRQAPGKGREWVSAIDSGGSTYYAD SLKGRFTISRDNSKNTLYLQMNSLRAEDTAVYFCNAYRFRDYWGQGTLVTVSS".replace(" ", "")

FAS_ECD = "QVTDINSKGLELRKTVTTVETQNLEGLHHDGQFCHKPCPPGERKARDCTVNGDEPDCVPCQEGKEYTDKAHFSSKCRRCRLCDEGHGLEVEINCTRTQNTKCRCKPNFFCNSTVCEHCDPCTKCEHGIIKECTLTSNTKCKEEGSRSN"

def predict_complex(api_key: str, output_dir: Path) -> Path:
    """
    Predict 3E12 VHH + Fas ECD complex structure using Boltz-2.
    """
    print("=" * 70)
    print("BOLTZ-2 COMPLEX PREDICTION")
    print("=" * 70)
    print(f"Chain A: Fas Receptor ECD ({len(FAS_ECD)} aa)")
    print(f"Chain B: 3E12 VHH ({len(VHH_3E12)} aa)")
    print(f"Total: {len(FAS_ECD) + len(VHH_3E12)} aa")
    print("=" * 70)
    print()
    
    # Prepare multi-chain payload
    payload = {
        "polymers": [
            {
                "id": "A",
                "molecule_type": "protein",
                "sequence": FAS_ECD
            },
            {
                "id": "B",
                "molecule_type": "protein",
                "sequence": VHH_3E12
            }
        ],
        "recycling_steps": 3,
        "sampling_steps": 50,
        "diffusion_samples": 1,
        "step_scale": 1.638,
        "output_format": "mmcif"
    }
    
    headers = {
        "Content-Type": "application/json",
        "Authorization": f"Bearer {api_key}",
        "Accept": "application/json"
    }
    
    print("Submitting complex to Boltz-2 API...")
    print("(This may take 2-5 minutes for a complex structure)")
    print()
    
    try:
        data = json.dumps(payload).encode('utf-8')
        req = urllib.request.Request(
            NVIDIA_API_URL,
            data=data,
            headers=headers,
            method='POST'
        )
        
        start_time = time.time()
        
        # Longer timeout for complex
        with urllib.request.urlopen(req, timeout=900) as response:
            result = json.loads(response.read().decode('utf-8'))
        
        elapsed = time.time() - start_time
        print(f"✓ Prediction completed in {elapsed:.1f} seconds")
        
        # Extract structure
        if 'structure' in result:
            structure_content = result['structure']
        elif 'structures' in result and len(result['structures']) > 0:
            structure_content = result['structures'][0].get('structure', '')
        else:
            print(f"Response keys: {result.keys()}")
            raise RuntimeError("No structure in response")
        
        # Save mmCIF
        output_dir.mkdir(parents=True, exist_ok=True)
        cif_path = output_dir / "3E12_Fas_complex.cif"
        with open(cif_path, 'w') as f:
            f.write(structure_content)
        print(f"✓ Saved: {cif_path}")
        
        # Print confidence
        if 'confidence_scores' in result:
            scores = result['confidence_scores']
            if isinstance(scores, list) and len(scores) > 0:
                print(f"✓ Confidence score: {scores[0]:.3f}")
        
        # Also save as PDB (simple conversion)
        pdb_path = output_dir / "3E12_Fas_complex.pdb"
        convert_mmcif_to_pdb(structure_content, pdb_path)
        print(f"✓ Saved: {pdb_path}")
        
        return pdb_path
        
    except urllib.error.HTTPError as e:
        error_body = e.read().decode('utf-8') if e.fp else ""
        print(f"Boltz-2 API error: {e.code} - {e.reason}")
        if error_body:
            try:
                error_json = json.loads(error_body)
                print(f"Details: {error_json.get('detail', error_body)}")
            except:
                print(f"Details: {error_body[:500]}")
        raise
    except urllib.error.URLError as e:
        print(f"Network error: {e.reason}")
        raise


def convert_mmcif_to_pdb(mmcif_content: str, output_path: Path):
    """Convert mmCIF to PDB format."""
    pdb_lines = []
    lines = mmcif_content.split('\n')
    headers = []
    in_atom_loop = False
    atom_serial = 0
    
    for line in lines:
        line = line.strip()
        
        if line == 'loop_':
            in_atom_loop = False
            headers = []
        elif line.startswith('_atom_site.'):
            in_atom_loop = True
            header = line.split('.')[1].strip()
            headers.append(header)
        elif in_atom_loop and (line.startswith('ATOM') or line.startswith('HETATM')):
            parts = line.split()
            if len(parts) < 10:
                continue
            
            atom_serial += 1
            data = dict(zip(headers, parts))
            
            record_type = data.get('group_PDB', 'ATOM')
            atom_name = data.get('label_atom_id', 'CA')
            res_name = data.get('label_comp_id', 'ALA')
            chain_id = data.get('label_asym_id', 'A')
            if len(chain_id) > 1:
                chain_id = chain_id[0]
            res_seq = data.get('label_seq_id', '1')
            
            try:
                x = float(data.get('Cartn_x', 0))
                y = float(data.get('Cartn_y', 0))
                z = float(data.get('Cartn_z', 0))
                occupancy = float(data.get('occupancy', 1.0))
                b_factor = float(data.get('B_iso_or_equiv', 0.0))
            except ValueError:
                continue
            
            element = data.get('type_symbol', atom_name[0])
            
            if len(atom_name) < 4:
                atom_name_fmt = f" {atom_name:<3}"
            else:
                atom_name_fmt = f"{atom_name:<4}"
            
            pdb_line = (
                f"{record_type:<6}"
                f"{atom_serial:>5} "
                f"{atom_name_fmt}"
                f"{res_name:>3} "
                f"{chain_id}"
                f"{int(res_seq):>4}    "
                f"{x:>8.3f}"
                f"{y:>8.3f}"
                f"{z:>8.3f}"
                f"{occupancy:>6.2f}"
                f"{b_factor:>6.2f}"
                f"          "
                f"{element:>2}"
            )
            pdb_lines.append(pdb_line)
    
    pdb_content = "HEADER    3E12 VHH - FAS RECEPTOR COMPLEX (BOLTZ-2)\n"
    pdb_content += "REMARK   1 PREDICTED BY BOLTZ-2\n"
    pdb_content += "REMARK   2 CHAIN A: FAS RECEPTOR ECD (26-173)\n"
    pdb_content += "REMARK   3 CHAIN B: 3E12 VHH\n"
    pdb_content += '\n'.join(pdb_lines)
    pdb_content += "\nEND\n"
    
    with open(output_path, 'w') as f:
        f.write(pdb_content)


def create_pymol_script(pdb_path: Path, output_dir: Path) -> Path:
    """Create PyMOL visualization script for the complex."""
    script_path = output_dir / "view_complex.pml"
    
    script = f'''# 3E12 VHH - Fas Receptor Complex Visualization
reinitialize

# Load complex
load {pdb_path.name}, complex

# Display
hide everything
show cartoon, complex
dss complex

# Color by chain
color marine, chain A      # Fas receptor - blue
color firebrick, chain B   # 3E12 VHH - red

# Quality
set cartoon_fancy_helices, 1
set cartoon_flat_sheets, 1
set cartoon_smooth_loops, 1

# Interface residues
select interface_fas, chain A and (chain B around 5)
select interface_vhh, chain B and (chain A around 5)
show sticks, interface_fas
show sticks, interface_vhh
color yellow, interface_fas
color orange, interface_vhh

# Background
bg_color white
set antialias, 2

# View
orient complex
zoom complex, 5

print ""
print "============================================"
print "3E12 VHH - Fas Receptor Complex"
print "============================================"
print "Chain A (Blue):  Fas Receptor ECD"
print "Chain B (Red):   3E12 VHH"
print "Yellow/Orange:   Interface residues"
print "============================================"
'''
    
    with open(script_path, 'w') as f:
        f.write(script)
    
    return script_path


def main():
    # Get API key
    api_key = os.environ.get('NVIDIA_API_KEY')
    if not api_key:
        # Try to read from config
        config_path = Path(__file__).parent / "config.txt"
        if config_path.exists():
            with open(config_path) as f:
                for line in f:
                    if line.startswith('NVIDIA_API_KEY='):
                        api_key = line.split('=')[1].strip()
                        break
    
    if not api_key:
        print("Error: Set NVIDIA_API_KEY environment variable")
        sys.exit(1)
    
    output_dir = Path(__file__).parent / "structures"
    
    try:
        pdb_path = predict_complex(api_key, output_dir)
        
        # Create PyMOL script
        script_path = create_pymol_script(pdb_path, output_dir)
        print(f"✓ PyMOL script: {script_path}")
        
        print()
        print("=" * 70)
        print("To visualize:")
        print(f"  cd structures && pymol view_complex.pml")
        print("=" * 70)
        
    except Exception as e:
        print(f"Error: {e}")
        import traceback
        traceback.print_exc()
        sys.exit(1)


if __name__ == '__main__':
    main()

