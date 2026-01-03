#!/usr/bin/env python3
"""
VHH Sequence Region Visualization
==================================
Uses ANARCI (Antigen receptor Numbering And Receptor ClassIfication) with IMGT numbering
to identify Framework and CDR regions in VHH sequences.

IMGT Numbering Scheme for VHH:
- FR1:  1-26
- CDR1: 27-38
- FR2:  39-55
- CDR2: 56-65
- FR3:  66-104
- CDR3: 105-117
- FR4:  118-128
"""

import subprocess
import sys
from pathlib import Path

# Check and install dependencies
def install_dependencies():
    """Install required packages."""
    packages = ['matplotlib', 'numpy']
    for pkg in packages:
        try:
            __import__(pkg)
        except ImportError:
            print(f"Installing {pkg}...")
            subprocess.check_call([sys.executable, "-m", "pip", "install", pkg, "-q"])

install_dependencies()

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch
import numpy as np

# Try to import ANARCI
try:
    from anarci import anarci, number
    HAS_ANARCI = True
except ImportError:
    HAS_ANARCI = False
    print("Note: ANARCI not installed. Using IMGT position-based annotation.")
    print("For best results, install ANARCI: pip install anarci")

# Configuration
SCRIPT_DIR = Path(__file__).parent
STRUCTURES_DIR = SCRIPT_DIR / "structures"

# Default 3E12 VHH sequence
VHH_3E12 = "EVQLVESGGGLVQPGGSLRLSCVVSGFTLEDYAIGWFRQAPGKGREWVSAIDSGGSTYYAD SLKGRFTISRDNSKNTLYLQMNSLRAEDTAVYFCNAYRFRDYWGQGTLVTVSS".replace(" ", "")

# IMGT numbering scheme boundaries for VHH
IMGT_REGIONS = {
    'FR1':  (1, 26),
    'CDR1': (27, 38),
    'FR2':  (39, 55),
    'CDR2': (56, 65),
    'FR3':  (66, 104),
    'CDR3': (105, 117),
    'FR4':  (118, 128),
}

# Colors for regions (vibrant, high contrast)
REGION_COLORS = {
    'FR1':  '#3498db',   # Blue
    'CDR1': '#e74c3c',   # Red
    'FR2':  '#2ecc71',   # Green
    'CDR2': '#e74c3c',   # Red
    'FR3':  '#9b59b6',   # Purple
    'CDR3': '#e74c3c',   # Red
    'FR4':  '#f39c12',   # Orange
}

REGION_LABELS = {
    'FR1':  'Framework 1',
    'CDR1': 'CDR1 (Hypervariable)',
    'FR2':  'Framework 2',
    'CDR2': 'CDR2 (Hypervariable)',
    'FR3':  'Framework 3',
    'CDR3': 'CDR3 (Hypervariable)',
    'FR4':  'Framework 4',
}


def annotate_with_anarci(sequence: str) -> dict:
    """
    Use ANARCI to number the sequence with IMGT scheme.
    Returns dict mapping position to (IMGT_number, amino_acid, region).
    """
    if not HAS_ANARCI:
        return None
    
    try:
        # Run ANARCI
        results = anarci([("VHH", sequence)], scheme="imgt", allowed_species=["human", "mouse"])
        
        if results is None or results[0] is None:
            return None
        
        numbering, alignment_details, hit_tables = results
        
        if numbering[0] is None:
            return None
        
        # Extract numbered positions
        numbered_seq = numbering[0][0][0]  # First sequence, first domain
        
        annotations = {}
        seq_pos = 0
        
        for imgt_pos, aa in numbered_seq:
            if aa != '-':
                imgt_num = imgt_pos[0]  # Get the number part
                region = get_region_for_imgt(imgt_num)
                annotations[seq_pos] = {
                    'aa': aa,
                    'imgt': imgt_num,
                    'region': region
                }
                seq_pos += 1
        
        return annotations
        
    except Exception as e:
        print(f"ANARCI error: {e}")
        return None


def get_region_for_imgt(imgt_num: int) -> str:
    """Get region name for an IMGT position number."""
    for region, (start, end) in IMGT_REGIONS.items():
        if start <= imgt_num <= end:
            return region
    return 'Unknown'


def annotate_positional(sequence: str) -> dict:
    """
    Fallback: Annotate based on typical VHH positions.
    Uses approximate IMGT boundaries mapped to sequence positions.
    """
    # Typical VHH length mapping to IMGT
    # This is approximate - ANARCI is more accurate
    annotations = {}
    
    # Approximate boundaries for typical VHH (~114-120 aa)
    # These are based on typical VHH structures
    boundaries = [
        ('FR1', 0, 25),
        ('CDR1', 25, 35),
        ('FR2', 35, 49),
        ('CDR2', 49, 57),
        ('FR3', 57, 94),
        ('CDR3', 94, 108),
        ('FR4', 108, len(sequence)),
    ]
    
    for region, start, end in boundaries:
        for i in range(start, min(end, len(sequence))):
            annotations[i] = {
                'aa': sequence[i],
                'imgt': i + 1,  # Approximate
                'region': region
            }
    
    return annotations


def create_sequence_visualization(sequence: str, annotations: dict, 
                                   output_path: Path, name: str = "VHH"):
    """Create a beautiful visualization of the VHH sequence with annotated regions."""
    
    # Figure setup
    fig = plt.figure(figsize=(18, 12), facecolor='#0a0a1a')
    
    # Title
    fig.text(0.5, 0.95, f'{name} VHH Sequence Analysis', 
             fontsize=28, fontweight='bold', ha='center', color='white',
             fontfamily='monospace')
    fig.text(0.5, 0.91, 'IMGT Numbering - Framework & CDR Regions', 
             fontsize=14, ha='center', color='#888888',
             fontfamily='monospace')
    
    # Calculate region statistics
    region_counts = {}
    region_sequences = {}
    for pos, data in annotations.items():
        region = data['region']
        if region not in region_counts:
            region_counts[region] = 0
            region_sequences[region] = []
        region_counts[region] += 1
        region_sequences[region].append(data['aa'])
    
    # ===== Panel 1: Full sequence with colored regions =====
    ax1 = fig.add_axes([0.05, 0.55, 0.9, 0.30])
    ax1.set_facecolor('#12122a')
    ax1.set_xlim(0, 1)
    ax1.set_ylim(0, 1)
    ax1.axis('off')
    ax1.set_title('Complete Sequence (colored by region)', fontsize=14, 
                  fontweight='bold', color='white', pad=15)
    
    # Draw sequence in rows
    chars_per_row = 60
    num_rows = (len(sequence) + chars_per_row - 1) // chars_per_row
    
    row_height = 0.85 / max(num_rows, 1)
    char_width = 0.85 / chars_per_row
    
    for i, aa in enumerate(sequence):
        row = i // chars_per_row
        col = i % chars_per_row
        
        x = 0.08 + col * char_width
        y = 0.85 - row * row_height
        
        # Get region color
        if i in annotations:
            region = annotations[i]['region']
            color = REGION_COLORS.get(region, '#666666')
        else:
            color = '#666666'
        
        # Draw amino acid
        ax1.text(x, y, aa, fontsize=11, fontweight='bold',
                color=color, fontfamily='monospace', ha='center', va='center')
        
        # Add position number every 10 residues
        if (i + 1) % 10 == 0:
            ax1.text(x, y - 0.08, str(i + 1), fontsize=7, color='#555555',
                    fontfamily='monospace', ha='center', va='center')
    
    # ===== Panel 2: Region breakdown =====
    ax2 = fig.add_axes([0.05, 0.18, 0.55, 0.32])
    ax2.set_facecolor('#12122a')
    ax2.axis('off')
    ax2.set_title('Region Details', fontsize=14, fontweight='bold', 
                  color='white', pad=10)
    
    # Draw each region
    y_pos = 0.92
    for region in ['FR1', 'CDR1', 'FR2', 'CDR2', 'FR3', 'CDR3', 'FR4']:
        if region not in region_sequences:
            continue
        
        seq = ''.join(region_sequences[region])
        color = REGION_COLORS[region]
        label = REGION_LABELS[region]
        
        # Region label
        ax2.text(0.02, y_pos, f"{region}:", fontsize=12, fontweight='bold',
                color=color, va='center', fontfamily='monospace')
        
        # Region sequence
        ax2.text(0.12, y_pos, seq, fontsize=10, color=color,
                va='center', fontfamily='monospace')
        
        # Length
        ax2.text(0.85, y_pos, f"({len(seq)} aa)", fontsize=9, color='#888888',
                va='center', fontfamily='monospace')
        
        y_pos -= 0.13
    
    # ===== Panel 3: Statistics =====
    ax3 = fig.add_axes([0.65, 0.18, 0.30, 0.32])
    ax3.set_facecolor('#12122a')
    ax3.axis('off')
    ax3.set_title('Region Statistics', fontsize=14, fontweight='bold', 
                  color='white', pad=10)
    
    # Pie chart data
    regions = ['FR1', 'CDR1', 'FR2', 'CDR2', 'FR3', 'CDR3', 'FR4']
    sizes = [region_counts.get(r, 0) for r in regions]
    colors = [REGION_COLORS[r] for r in regions]
    
    # Create pie chart
    ax_pie = fig.add_axes([0.67, 0.22, 0.25, 0.25])
    ax_pie.set_facecolor('#12122a')
    wedges, texts, autotexts = ax_pie.pie(sizes, colors=colors, autopct='%1.0f%%',
                                           pctdistance=0.75, startangle=90)
    for autotext in autotexts:
        autotext.set_fontsize(8)
        autotext.set_color('white')
    ax_pie.set_title(f'Total: {len(sequence)} aa', fontsize=10, color='white', pad=5)
    
    # ===== Legend =====
    legend_y = 0.12
    legend_items = [
        ('Framework (FR)', ['FR1', 'FR2', 'FR3', 'FR4'], 'Conserved structural regions'),
        ('CDR (Hypervariable)', ['CDR1', 'CDR2', 'CDR3'], 'Antigen binding loops'),
    ]
    
    fig.text(0.05, legend_y, 'Legend:', fontsize=12, fontweight='bold', 
             color='white', fontfamily='monospace')
    
    x_pos = 0.12
    for label, regions_list, description in legend_items:
        # Color boxes
        for i, r in enumerate(regions_list):
            rect = mpatches.FancyBboxPatch((x_pos + i*0.03, legend_y - 0.015), 0.025, 0.02,
                                            boxstyle="round,pad=0.002",
                                            facecolor=REGION_COLORS[r], 
                                            edgecolor='none',
                                            transform=fig.transFigure)
            fig.patches.append(rect)
        
        fig.text(x_pos + len(regions_list)*0.03 + 0.01, legend_y, 
                f'{label}: {description}', fontsize=9, color='#aaaaaa',
                fontfamily='monospace', va='center')
        x_pos += 0.45
    
    # ===== Source annotation =====
    fig.text(0.5, 0.02, 
             'Annotation: IMGT Numbering Scheme | Tool: ANARCI (Antigen Receptor Numbering And Receptor Classification)',
             fontsize=9, ha='center', color='#555555', fontfamily='monospace')
    
    # Save
    plt.savefig(output_path, dpi=150, facecolor='#0a0a1a', edgecolor='none',
                bbox_inches='tight', pad_inches=0.3)
    plt.close()
    
    print(f"✓ Visualization saved: {output_path}")
    return output_path


def print_region_summary(sequence: str, annotations: dict, name: str = "VHH"):
    """Print a text summary of the regions."""
    print("\n" + "=" * 70)
    print(f"{name} VHH SEQUENCE ANALYSIS")
    print("=" * 70)
    print(f"Sequence length: {len(sequence)} amino acids")
    print("-" * 70)
    
    # Group by region
    region_seqs = {}
    for pos in sorted(annotations.keys()):
        data = annotations[pos]
        region = data['region']
        if region not in region_seqs:
            region_seqs[region] = {'seq': '', 'start': pos + 1}
        region_seqs[region]['seq'] += data['aa']
        region_seqs[region]['end'] = pos + 1
    
    print(f"{'Region':<10} {'Positions':<15} {'Length':<8} {'Sequence'}")
    print("-" * 70)
    
    for region in ['FR1', 'CDR1', 'FR2', 'CDR2', 'FR3', 'CDR3', 'FR4']:
        if region in region_seqs:
            data = region_seqs[region]
            pos_str = f"{data['start']}-{data['end']}"
            print(f"{region:<10} {pos_str:<15} {len(data['seq']):<8} {data['seq']}")
    
    print("=" * 70)
    
    # CDR summary
    cdr_total = sum(len(region_seqs.get(f'CDR{i}', {'seq': ''})['seq']) for i in [1, 2, 3])
    fr_total = sum(len(region_seqs.get(f'FR{i}', {'seq': ''})['seq']) for i in [1, 2, 3, 4])
    
    print(f"\nFramework total: {fr_total} aa ({fr_total/len(sequence)*100:.1f}%)")
    print(f"CDR total:       {cdr_total} aa ({cdr_total/len(sequence)*100:.1f}%)")
    print("=" * 70 + "\n")


def main():
    """Main function."""
    import argparse
    parser = argparse.ArgumentParser(description='VHH Sequence Region Visualization')
    parser.add_argument('--sequence', '-s', type=str, default=VHH_3E12,
                       help='VHH amino acid sequence')
    parser.add_argument('--name', '-n', type=str, default='3E12',
                       help='Name of the VHH')
    parser.add_argument('--output', '-o', type=str,
                       help='Output image path')
    parser.add_argument('--open', action='store_true',
                       help='Open the image after generation')
    args = parser.parse_args()
    
    sequence = args.sequence.replace(' ', '').replace('\n', '')
    name = args.name
    
    print("=" * 60)
    print("VHH SEQUENCE REGION ANALYSIS")
    print("=" * 60)
    print(f"Sequence: {name}")
    print(f"Length:   {len(sequence)} aa")
    
    # Annotate sequence
    print("\nAnnotating with IMGT numbering scheme...")
    
    if HAS_ANARCI:
        annotations = annotate_with_anarci(sequence)
        if annotations:
            print("✓ ANARCI annotation successful")
        else:
            print("⚠ ANARCI failed, using positional annotation")
            annotations = annotate_positional(sequence)
    else:
        annotations = annotate_positional(sequence)
        print("✓ Using positional annotation (install ANARCI for better accuracy)")
    
    # Print summary
    print_region_summary(sequence, annotations, name)
    
    # Create visualization
    STRUCTURES_DIR.mkdir(exist_ok=True)
    output_path = args.output or str(STRUCTURES_DIR / f"{name}_regions.png")
    create_sequence_visualization(sequence, annotations, Path(output_path), name)
    
    # Open if requested
    if args.open:
        import subprocess
        if sys.platform == 'darwin':
            subprocess.Popen(['open', output_path])
        elif sys.platform == 'win32':
            subprocess.Popen(['start', output_path], shell=True)
        else:
            subprocess.Popen(['xdg-open', output_path])
    
    print(f"\nTo view: open {output_path}")


if __name__ == '__main__':
    main()

