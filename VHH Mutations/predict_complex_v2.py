#!/usr/bin/env python3
"""
Boltz-2 Complex Prediction V2: 3E12 VHH + Fas Receptor
Fixed to ensure both chains are captured
"""

import json
import os
import sys
import time
from pathlib import Path
import urllib.request
import urllib.error

NVIDIA_API_URL = "https://health.api.nvidia.com/v1/biology/mit/boltz2/predict"

# Sequences (UniProt for Fas, user provided for 3E12)
FAS_ECD = "QVTDINSKGLELRKTVTTVETQNLEGLHHDGQFCHKPCPPGERKARDCTVNGDEPDCVPCQEGKEYTDKAHFSSKCRRCRLCDEGHGLEVEINCTRTQNTKCRCKPNFFCNSTVCEHCDPCTKCEHGIIKECTLTSNTKCKEEGSRSN"

VHH_3E12 = "EVQLVESGGGLVQPGGSLRLSCVVSGFTLEDYAIGWFRQAPGKGREWVSAIDSGGSTYYAD SLKGRFTISRDNSKNTLYLQMNSLRAEDTAVYFCNAYRFRDYWGQGTLVTVSS".replace(" ", "")

def predict_complex(api_key: str, output_dir: Path) -> Path:
    print("=" * 70)
    print("BOLTZ-2 COMPLEX PREDICTION V2")
    print("=" * 70)
    print(f"Chain A: Fas Receptor ECD (26-173) - {len(FAS_ECD)} aa")
    print(f"Chain B: 3E12 VHH - {len(VHH_3E12)} aa")
    print(f"Total: {len(FAS_ECD) + len(VHH_3E12)} aa")
    print("=" * 70)
    
    # Multi-chain payload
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
    
    print("\nSubmitting to Boltz-2...")
    
    try:
        data = json.dumps(payload).encode('utf-8')
        req = urllib.request.Request(NVIDIA_API_URL, data=data, headers=headers, method='POST')
        
        start = time.time()
        with urllib.request.urlopen(req, timeout=900) as response:
            result = json.loads(response.read().decode('utf-8'))
        elapsed = time.time() - start
        
        print(f"✓ Completed in {elapsed:.1f}s")
        
        # Save full response for debugging
        output_dir.mkdir(parents=True, exist_ok=True)
        with open(output_dir / "boltz2_response.json", 'w') as f:
            # Don't save full structure in JSON, just metadata
            debug_result = {k: v for k, v in result.items() if k != 'structure'}
            debug_result['structure_length'] = len(result.get('structure', ''))
            json.dump(debug_result, f, indent=2)
        
        # Get structure (may be in 'structures' array)
        structure = result.get('structure', '')
        if not structure and 'structures' in result:
            structures = result['structures']
            if structures and len(structures) > 0:
                structure = structures[0] if isinstance(structures[0], str) else structures[0].get('structure', '')
        
        if not structure:
            print("ERROR: No structure in response")
            print(f"Response keys: {result.keys()}")
            # Save full response for debugging
            with open(output_dir / "boltz2_debug.json", 'w') as f:
                json.dump(result, f, indent=2, default=str)
            print(f"Saved debug info to boltz2_debug.json")
            return None
        
        # Save mmCIF
        cif_path = output_dir / "3E12_Fas_complex_v2.cif"
        with open(cif_path, 'w') as f:
            f.write(structure)
        print(f"✓ Saved: {cif_path}")
        
        # Analyze structure
        atom_lines = [l for l in structure.split('\n') if l.startswith('ATOM')]
        print(f"  Total atoms: {len(atom_lines)}")
        
        # Check chains
        chains = set()
        for line in atom_lines:
            parts = line.split()
            if len(parts) > 8:
                chains.add(parts[8])  # label_asym_id position may vary
        print(f"  Chains found: {chains}")
        
        # Confidence
        if 'confidence_scores' in result:
            scores = result['confidence_scores']
            if scores:
                print(f"✓ Confidence: {scores[0]:.3f}")
        
        return cif_path
        
    except urllib.error.HTTPError as e:
        error_body = e.read().decode('utf-8') if e.fp else ""
        print(f"API Error: {e.code}")
        print(error_body[:500])
        raise


def main():
    api_key = os.environ.get('NVIDIA_API_KEY')
    if not api_key:
        config = Path(__file__).parent / "config.txt"
        if config.exists():
            for line in open(config):
                if line.startswith('NVIDIA_API_KEY='):
                    api_key = line.split('=')[1].strip()
    
    if not api_key:
        print("Set NVIDIA_API_KEY")
        sys.exit(1)
    
    output_dir = Path(__file__).parent / "structures"
    
    cif_path = predict_complex(api_key, output_dir)
    
    if cif_path:
        # Create PyMOL script
        pml = output_dir / "view_complex_v2.pml"
        pml.write_text(f'''# 3E12 + Fas Complex V2
reinitialize
load {cif_path.name}, complex
hide everything
show cartoon, complex
dss complex
spectrum chain, blue_red, complex
bg_color white
orient
zoom complex, 5
print "Loaded complex"
''')
        print(f"✓ PyMOL: {pml}")
        print(f"\nRun: cd structures && pymol view_complex_v2.pml")


if __name__ == '__main__':
    main()

