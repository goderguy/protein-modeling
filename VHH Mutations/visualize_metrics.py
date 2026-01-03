#!/usr/bin/env python3
"""
Boltz-2 Metrics Visualization
Generates a visual metrics table alongside PyMOL structure visualization
Automatically stores all predictions in the VHH database
"""

import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path
import urllib.request
import urllib.error

# Import database module
from vhh_database import VHHDatabase, print_summary

# Check for matplotlib
try:
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches
    from matplotlib.table import Table
except ImportError:
    print("Installing matplotlib...")
    subprocess.check_call([sys.executable, "-m", "pip", "install", "matplotlib", "-q"])
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches
    from matplotlib.table import Table

# Configuration
SCRIPT_DIR = Path(__file__).parent
STRUCTURES_DIR = SCRIPT_DIR / "structures"
CONFIG_FILE = SCRIPT_DIR / "config.txt"

# Sequences
FAS_ECD = "QVTDINSKGLELRKTVTTVETQNLEGLHHDGQFCHKPCPPGERKARDCTVNGDEPDCVPCQEGKEYTDKAHFSSKCRRCRLCDEGHGLEVEINCTRTQNTKCRCKPNFFCNSTVCEHCDPCTKCEHGIIKECTLTSNTKCKEEGSRSN"
VHH_3E12 = "EVQLVESGGGLVQPGGSLRLSCVVSGFTLEDYAIGWFRQAPGKGREWVSAIDSGGSTYYADSLKGRFTISRDNSKNTLYLQMNSLRAEDTAVYFCNAYRFRDYWGQGTLVTVSS"


def get_color_for_score(score, metric_type="default"):
    """Return color based on score quality."""
    if metric_type == "pde":  # Lower is better for PDE
        if score < 2:
            return "#2ecc71"  # Green
        elif score < 5:
            return "#f39c12"  # Orange
        else:
            return "#e74c3c"  # Red
    else:  # Higher is better for most metrics
        if score >= 0.8:
            return "#2ecc71"  # Green - Excellent
        elif score >= 0.6:
            return "#3498db"  # Blue - Good
        elif score >= 0.4:
            return "#f39c12"  # Orange - Moderate
        else:
            return "#e74c3c"  # Red - Low


def get_quality_label(score, metric_type="default"):
    """Return quality label based on score."""
    if metric_type == "pde":
        if score < 2:
            return "Excellent"
        elif score < 5:
            return "Moderate"
        else:
            return "Poor"
    else:
        if score >= 0.8:
            return "Excellent"
        elif score >= 0.6:
            return "Good"
        elif score >= 0.4:
            return "Moderate"
        else:
            return "Low"


def load_api_key():
    """Load NVIDIA API key from config file."""
    api_key = os.environ.get('NVIDIA_API_KEY')
    if not api_key and CONFIG_FILE.exists():
        for line in open(CONFIG_FILE):
            if line.startswith('NVIDIA_API_KEY='):
                api_key = line.split('=')[1].strip()
    return api_key


def run_prediction(api_key, variant_name="3E12", variant_seq=None, 
                   target_name="Fas_ECD", target_seq=None):
    """Run Boltz-2 prediction and return results."""
    # Use defaults if not provided
    if variant_seq is None:
        variant_seq = VHH_3E12
    if target_seq is None:
        target_seq = FAS_ECD
    
    payload = {
        "polymers": [
            {"id": "A", "molecule_type": "protein", "sequence": target_seq},
            {"id": "B", "molecule_type": "protein", "sequence": variant_seq}
        ],
        "recycling_steps": 3,
        "sampling_steps": 50,
        "diffusion_samples": 1,
        "output_format": "mmcif"
    }
    
    headers = {
        "Content-Type": "application/json",
        "Authorization": f"Bearer {api_key}",
        "Accept": "application/json"
    }
    
    print(f"Running Boltz-2 prediction for {variant_name}...")
    start_time = time.time()
    
    req = urllib.request.Request(
        "https://health.api.nvidia.com/v1/biology/mit/boltz2/predict",
        data=json.dumps(payload).encode('utf-8'),
        headers=headers,
        method='POST'
    )
    
    with urllib.request.urlopen(req, timeout=900) as response:
        result = json.loads(response.read().decode('utf-8'))
    
    prediction_time = time.time() - start_time
    result['_prediction_time'] = prediction_time
    result['_variant_name'] = variant_name
    result['_variant_seq'] = variant_seq
    result['_target_name'] = target_name
    result['_target_seq'] = target_seq
    
    # Save structure
    structure_path = None
    if 'structures' in result and result['structures']:
        structure = result['structures'][0].get('structure', '')
        cif_path = STRUCTURES_DIR / f"{variant_name}_{target_name}_complex.cif"
        with open(cif_path, 'w') as f:
            f.write(structure)
        structure_path = str(cif_path)
        result['_structure_path'] = structure_path
        print(f"✓ Structure saved: {cif_path}")
    
    print(f"✓ Prediction completed in {prediction_time:.1f}s")
    
    return result


def store_in_database(result, db_path="vhh_predictions.db"):
    """Store prediction results in the database."""
    db = VHHDatabase(db_path)
    
    pred_id = db.add_prediction(
        variant_name=result.get('_variant_name', 'unknown'),
        variant_seq=result.get('_variant_seq', ''),
        target_name=result.get('_target_name', 'unknown'),
        target_seq=result.get('_target_seq', ''),
        boltz2_result=result,
        structure_path=result.get('_structure_path'),
        prediction_time=result.get('_prediction_time')
    )
    
    print(f"✓ Stored in database: prediction_id={pred_id}")
    
    return db, pred_id


def extract_plddt_from_cif(cif_path):
    """Extract per-residue pLDDT scores from mmCIF file."""
    if not cif_path.exists():
        return None, None
    
    with open(cif_path) as f:
        content = f.read()
    
    # Parse pLDDT from ma_qa_metric_local section
    plddt_pattern = r'(\d+)\s+1\s+([AB])\s+(\d+)\s+(\w+)\s+1\s+([\d.]+)'
    matches = re.findall(plddt_pattern, content)
    
    chain_a = [float(m[4]) for m in matches if m[1] == 'A']
    chain_b = [float(m[4]) for m in matches if m[1] == 'B']
    
    return chain_a, chain_b


def create_metrics_image(result, output_path):
    """Create a beautiful metrics visualization image."""
    
    # Extract metrics
    confidence = result.get('confidence_scores', [0])[0]
    ptm = result.get('ptm_scores', [0])[0]
    iptm = result.get('iptm_scores', [0])[0]
    chains_ptm = result.get('chains_ptm_scores', [0, 0])
    complex_plddt = result.get('complex_plddt_scores', [0])[0]
    interface_plddt = result.get('complex_iplddt_scores', [0])[0]
    complex_pde = result.get('complex_pde_scores', [0])[0]
    interface_pde = result.get('complex_ipde_scores', [0])[0]
    
    # Create figure with dark theme
    fig = plt.figure(figsize=(14, 10), facecolor='#1a1a2e')
    
    # Title
    fig.text(0.5, 0.95, '3E12 VHH + Fas Receptor Complex', 
             fontsize=24, fontweight='bold', ha='center', color='white',
             fontfamily='monospace')
    fig.text(0.5, 0.91, 'Boltz-2 Prediction Confidence Metrics', 
             fontsize=14, ha='center', color='#888888',
             fontfamily='monospace')
    
    # Create subplots
    gs = fig.add_gridspec(3, 2, hspace=0.4, wspace=0.3, 
                          left=0.08, right=0.92, top=0.85, bottom=0.08)
    
    # ===== PANEL 1: Overall Metrics =====
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.set_facecolor('#16213e')
    ax1.set_xlim(0, 1)
    ax1.set_ylim(0, 1)
    ax1.axis('off')
    ax1.set_title('Overall Quality', fontsize=14, fontweight='bold', 
                  color='white', pad=10)
    
    metrics_overall = [
        ('Overall Confidence', confidence, 'default'),
        ('pTM Score', ptm, 'default'),
        ('iPTM (Interface)', iptm, 'default'),
    ]
    
    for i, (name, value, mtype) in enumerate(metrics_overall):
        y = 0.75 - i * 0.3
        color = get_color_for_score(value, mtype)
        quality = get_quality_label(value, mtype)
        
        # Metric name
        ax1.text(0.05, y, name, fontsize=11, color='white', va='center')
        # Value with colored background
        rect = mpatches.FancyBboxPatch((0.55, y-0.08), 0.2, 0.16, 
                                        boxstyle="round,pad=0.02",
                                        facecolor=color, edgecolor='none')
        ax1.add_patch(rect)
        ax1.text(0.65, y, f'{value:.3f}', fontsize=12, fontweight='bold',
                color='white', va='center', ha='center')
        # Quality label
        ax1.text(0.82, y, quality, fontsize=10, color=color, va='center')
    
    # ===== PANEL 2: Chain-Specific Metrics =====
    ax2 = fig.add_subplot(gs[0, 1])
    ax2.set_facecolor('#16213e')
    ax2.set_xlim(0, 1)
    ax2.set_ylim(0, 1)
    ax2.axis('off')
    ax2.set_title('Per-Chain Quality', fontsize=14, fontweight='bold', 
                  color='white', pad=10)
    
    chain_metrics = [
        ('Chain A (Fas Receptor)', chains_ptm[0] if len(chains_ptm) > 0 else 0),
        ('Chain B (3E12 VHH)', chains_ptm[1] if len(chains_ptm) > 1 else 0),
    ]
    
    for i, (name, value) in enumerate(chain_metrics):
        y = 0.7 - i * 0.35
        color = get_color_for_score(value)
        quality = get_quality_label(value)
        
        ax2.text(0.05, y, name, fontsize=11, color='white', va='center')
        rect = mpatches.FancyBboxPatch((0.55, y-0.08), 0.2, 0.16,
                                        boxstyle="round,pad=0.02",
                                        facecolor=color, edgecolor='none')
        ax2.add_patch(rect)
        ax2.text(0.65, y, f'{value:.3f}', fontsize=12, fontweight='bold',
                color='white', va='center', ha='center')
        ax2.text(0.82, y, quality, fontsize=10, color=color, va='center')
    
    # ===== PANEL 3: pLDDT Metrics =====
    ax3 = fig.add_subplot(gs[1, 0])
    ax3.set_facecolor('#16213e')
    ax3.set_xlim(0, 1)
    ax3.set_ylim(0, 1)
    ax3.axis('off')
    ax3.set_title('pLDDT Confidence', fontsize=14, fontweight='bold', 
                  color='white', pad=10)
    
    plddt_metrics = [
        ('Complex pLDDT', complex_plddt * 100 if complex_plddt < 1 else complex_plddt),
        ('Interface pLDDT', interface_plddt * 100 if interface_plddt < 1 else interface_plddt),
    ]
    
    for i, (name, value) in enumerate(plddt_metrics):
        y = 0.7 - i * 0.35
        # pLDDT is 0-100 scale
        norm_value = value / 100 if value > 1 else value
        color = get_color_for_score(norm_value)
        quality = get_quality_label(norm_value)
        
        ax3.text(0.05, y, name, fontsize=11, color='white', va='center')
        rect = mpatches.FancyBboxPatch((0.55, y-0.08), 0.2, 0.16,
                                        boxstyle="round,pad=0.02",
                                        facecolor=color, edgecolor='none')
        ax3.add_patch(rect)
        ax3.text(0.65, y, f'{value:.1f}', fontsize=12, fontweight='bold',
                color='white', va='center', ha='center')
        ax3.text(0.82, y, quality, fontsize=10, color=color, va='center')
    
    # ===== PANEL 4: Distance Error Metrics =====
    ax4 = fig.add_subplot(gs[1, 1])
    ax4.set_facecolor('#16213e')
    ax4.set_xlim(0, 1)
    ax4.set_ylim(0, 1)
    ax4.axis('off')
    ax4.set_title('Predicted Distance Error (Å)', fontsize=14, fontweight='bold', 
                  color='white', pad=10)
    
    pde_metrics = [
        ('Complex PDE', complex_pde),
        ('Interface PDE', interface_pde),
    ]
    
    for i, (name, value) in enumerate(pde_metrics):
        y = 0.7 - i * 0.35
        color = get_color_for_score(value, 'pde')
        quality = get_quality_label(value, 'pde')
        
        ax4.text(0.05, y, name, fontsize=11, color='white', va='center')
        rect = mpatches.FancyBboxPatch((0.55, y-0.08), 0.2, 0.16,
                                        boxstyle="round,pad=0.02",
                                        facecolor=color, edgecolor='none')
        ax4.add_patch(rect)
        ax4.text(0.65, y, f'{value:.2f}', fontsize=12, fontweight='bold',
                color='white', va='center', ha='center')
        ax4.text(0.82, y, quality, fontsize=10, color=color, va='center')
    
    # ===== PANEL 5: Summary Bar Chart =====
    ax5 = fig.add_subplot(gs[2, :])
    ax5.set_facecolor('#16213e')
    
    # Data for bar chart
    labels = ['Overall\nConfidence', 'pTM', 'iPTM', 'Chain A\npTM', 'Chain B\npTM']
    values = [confidence, ptm, iptm, 
              chains_ptm[0] if len(chains_ptm) > 0 else 0,
              chains_ptm[1] if len(chains_ptm) > 1 else 0]
    colors = [get_color_for_score(v) for v in values]
    
    bars = ax5.bar(labels, values, color=colors, edgecolor='white', linewidth=1)
    
    # Add value labels on bars
    for bar, val in zip(bars, values):
        height = bar.get_height()
        ax5.text(bar.get_x() + bar.get_width()/2., height + 0.02,
                f'{val:.3f}', ha='center', va='bottom', 
                color='white', fontsize=10, fontweight='bold')
    
    ax5.set_ylim(0, 1.15)
    ax5.set_ylabel('Score', color='white', fontsize=12)
    ax5.tick_params(colors='white')
    ax5.spines['bottom'].set_color('white')
    ax5.spines['left'].set_color('white')
    ax5.spines['top'].set_visible(False)
    ax5.spines['right'].set_visible(False)
    
    # Add threshold lines
    ax5.axhline(y=0.8, color='#2ecc71', linestyle='--', alpha=0.5, label='Excellent (0.8)')
    ax5.axhline(y=0.6, color='#3498db', linestyle='--', alpha=0.5, label='Good (0.6)')
    ax5.axhline(y=0.4, color='#f39c12', linestyle='--', alpha=0.5, label='Moderate (0.4)')
    
    ax5.legend(loc='upper right', facecolor='#16213e', edgecolor='white',
               labelcolor='white', fontsize=9)
    
    # ===== Legend =====
    legend_text = """
    Score Interpretation:
    ■ Excellent (≥0.8)  ■ Good (0.6-0.8)  ■ Moderate (0.4-0.6)  ■ Low (<0.4)
    
    Key Metrics:
    • pTM: Global fold accuracy
    • iPTM: Interface/binding confidence
    • pLDDT: Per-residue confidence (0-100)
    • PDE: Predicted distance error (lower is better)
    """
    fig.text(0.5, 0.02, legend_text.strip(), fontsize=9, ha='center', 
             color='#888888', fontfamily='monospace')
    
    # Save
    plt.savefig(output_path, dpi=150, facecolor='#1a1a2e', edgecolor='none',
                bbox_inches='tight', pad_inches=0.3)
    plt.close()
    
    print(f"✓ Metrics image saved: {output_path}")
    return output_path


def create_pymol_script(cif_path, output_path):
    """Create PyMOL visualization script."""
    script = f'''# 3E12 VHH + Fas Receptor Complex Visualization
reinitialize

# Load structure
load {cif_path.name}, complex

# Setup
hide everything
dss complex
show cartoon, complex

# Color by chain
color skyblue, chain A
color salmon, chain B

# Highlight interface
select interface_fas, chain A and (chain B around 5)
select interface_vhh, chain B and (chain A around 5)
show sticks, interface_fas or interface_vhh
color yellow, interface_fas
color orange, interface_vhh

# Quality settings
set cartoon_fancy_helices, 1
set cartoon_flat_sheets, 1
set antialias, 2
bg_color white

# Orient
orient complex
zoom complex, 5

print "Structure loaded - see metrics image for confidence scores"
'''
    with open(output_path, 'w') as f:
        f.write(script)
    print(f"✓ PyMOL script saved: {output_path}")
    return output_path


def open_visualizations(metrics_image, pml_path):
    """Open the metrics image and PyMOL visualization."""
    print("\nOpening visualizations...")
    
    # Open metrics image
    if sys.platform == 'darwin':  # macOS
        subprocess.Popen(['open', str(metrics_image)])
    elif sys.platform == 'win32':  # Windows
        subprocess.Popen(['start', str(metrics_image)], shell=True)
    else:  # Linux
        subprocess.Popen(['xdg-open', str(metrics_image)])
    
    # Open PyMOL
    pymol_app = "/Applications/PyMOL.app/Contents/MacOS/PyMOL"
    if os.path.exists(pymol_app):
        subprocess.Popen([pymol_app, str(pml_path)], cwd=str(STRUCTURES_DIR))
    else:
        print(f"PyMOL not found at {pymol_app}")
        print(f"Run manually: pymol {pml_path}")


def main():
    """Main function - generate metrics and open visualizations."""
    import argparse
    parser = argparse.ArgumentParser(description='Boltz-2 Metrics Visualization')
    parser.add_argument('--open', action='store_true', 
                       help='Open PyMOL and metrics image after generation')
    args = parser.parse_args()
    
    print("=" * 60)
    print("BOLTZ-2 METRICS VISUALIZATION")
    print("=" * 60)
    
    # Load API key
    api_key = load_api_key()
    if not api_key:
        print("ERROR: NVIDIA API key not found")
        sys.exit(1)
    
    # Create output directory
    STRUCTURES_DIR.mkdir(exist_ok=True)
    
    # Run prediction
    result = run_prediction(
        api_key,
        variant_name="3E12",
        variant_seq=VHH_3E12,
        target_name="Fas_ECD",
        target_seq=FAS_ECD
    )
    
    # Store in database
    db_path = SCRIPT_DIR / "vhh_predictions.db"
    db, pred_id = store_in_database(result, str(db_path))
    
    # Generate metrics image
    metrics_image = STRUCTURES_DIR / "metrics_dashboard.png"
    create_metrics_image(result, metrics_image)
    
    # Generate PyMOL script
    cif_path = STRUCTURES_DIR / f"{result.get('_variant_name', '3E12')}_{result.get('_target_name', 'Fas_ECD')}_complex.cif"
    pml_path = STRUCTURES_DIR / "view_with_metrics.pml"
    create_pymol_script(cif_path, pml_path)
    
    # Print database summary
    print_summary(db)
    
    # Export to CSV
    csv_path = SCRIPT_DIR / "vhh_predictions.csv"
    db.export_to_csv(str(csv_path))
    
    db.close()
    
    print("\n" + "=" * 60)
    print("DONE!")
    print("=" * 60)
    print(f"\nFiles created:")
    print(f"  • Metrics image: {metrics_image}")
    print(f"  • Structure: {cif_path}")
    print(f"  • PyMOL script: {pml_path}")
    print(f"  • Database: {db_path}")
    print(f"  • CSV export: {csv_path}")
    
    # Open visualizations if requested
    if args.open:
        open_visualizations(metrics_image, pml_path)
    else:
        print(f"\nTo view (or use --open flag):")
        print(f"  open {metrics_image}")
        print(f"  pymol {pml_path}")


if __name__ == '__main__':
    main()

