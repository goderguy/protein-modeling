#!/usr/bin/env python3
"""
Fas Receptor ECD Sequence Analysis
===================================
Analyzes the Fas receptor extracellular domain (ECD) sequence,
identifying Cysteine-Rich Domains (CRDs) characteristic of TNF receptor superfamily.
"""

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from pathlib import Path
import numpy as np

# Fas ECD sequence (UniProt P25445, residues 26-173)
FAS_ECD = "QVTDINSKGLELRKTVTTVETQNLEGLHHDGQFCHKPCPPGERKARDCTVNGDEPDCVPCQEGKEYTDKAHFSSKCRRCRLCDEGHGLEVEINCTRTQNTKCRCKPNFFCNSTVCEHCDPCTKCEHGIIKECTLTSNTKCKEEGSRSN"
FAS_NAME = "Fas Receptor ECD"

# CRD domains (UniProt annotation for Fas/TNFRSF6)
# Positions relative to full protein, adjusted for ECD starting at 26
CRD_DOMAINS = {
    'CRD1': (27, 66),   # First cysteine-rich domain
    'CRD2': (69, 107),  # Second cysteine-rich domain  
    'CRD3': (110, 147), # Third cysteine-rich domain
}

# Colors for CRDs
CRD_COLORS = {
    'CRD1': '#e74c3c',  # Red
    'CRD2': '#3498db',  # Blue
    'CRD3': '#2ecc71',  # Green
    'Linker': '#95a5a6', # Gray
}

SCRIPT_DIR = Path(__file__).parent
STRUCTURES_DIR = SCRIPT_DIR / "structures"


def map_position_to_sequence(uniprot_pos: int, ecd_start: int = 26) -> int:
    """Map UniProt position to ECD sequence index (0-based)."""
    return uniprot_pos - ecd_start


def analyze_fas_ecd(sequence: str) -> dict:
    """Analyze Fas ECD sequence and identify CRD regions."""
    
    ecd_start = 26  # ECD starts at UniProt position 26
    annotations = {}
    
    for i, aa in enumerate(sequence):
        uniprot_pos = ecd_start + i
        
        # Find which CRD this position belongs to
        region = 'Linker'
        for crd_name, (start, end) in CRD_DOMAINS.items():
            if start <= uniprot_pos <= end:
                region = crd_name
                break
        
        annotations[i] = {
            'aa': aa,
            'uniprot_pos': uniprot_pos,
            'region': region,
            'is_cysteine': aa == 'C'
        }
    
    return annotations


def create_visualization(sequence: str, annotations: dict, output_path: Path):
    """Create visualization of Fas ECD with CRD annotations."""
    
    fig = plt.figure(figsize=(18, 14), facecolor='#0a0a1a')
    
    # Title
    fig.text(0.5, 0.96, 'Fas Receptor ECD Analysis', 
             fontsize=28, fontweight='bold', ha='center', color='white',
             fontfamily='monospace')
    fig.text(0.5, 0.92, 'UniProt P25445 | Residues 26-173 | Cysteine-Rich Domains (CRDs)', 
             fontsize=12, ha='center', color='#888888',
             fontfamily='monospace')
    
    # ===== Panel 1: Full sequence with CRD coloring =====
    ax1 = fig.add_axes([0.05, 0.58, 0.9, 0.28])
    ax1.set_facecolor('#12122a')
    ax1.set_xlim(0, 1)
    ax1.set_ylim(0, 1)
    ax1.axis('off')
    ax1.set_title('Complete ECD Sequence (colored by CRD)', fontsize=14, 
                  fontweight='bold', color='white', pad=15)
    
    # Draw sequence
    chars_per_row = 50
    num_rows = (len(sequence) + chars_per_row - 1) // chars_per_row
    row_height = 0.85 / max(num_rows, 1)
    char_width = 0.85 / chars_per_row
    
    for i, aa in enumerate(sequence):
        row = i // chars_per_row
        col = i % chars_per_row
        
        x = 0.08 + col * char_width
        y = 0.85 - row * row_height
        
        region = annotations[i]['region']
        color = CRD_COLORS.get(region, '#666666')
        
        # Highlight cysteines
        fontweight = 'bold'
        fontsize = 11
        if annotations[i]['is_cysteine']:
            fontsize = 13
            # Add yellow background for cysteines
            rect = mpatches.FancyBboxPatch(
                (x - 0.007, y - 0.035), 0.014, 0.07,
                boxstyle="round,pad=0.002",
                facecolor='#f1c40f', alpha=0.3,
                edgecolor='none',
                transform=ax1.transAxes
            )
            ax1.add_patch(rect)
        
        ax1.text(x, y, aa, fontsize=fontsize, fontweight=fontweight,
                color=color, fontfamily='monospace', ha='center', va='center')
        
        # Position numbers every 10 residues
        if (i + 1) % 10 == 0:
            ax1.text(x, y - 0.08, str(annotations[i]['uniprot_pos']), 
                    fontsize=7, color='#555555',
                    fontfamily='monospace', ha='center', va='center')
    
    # ===== Panel 2: CRD Domain Map =====
    ax2 = fig.add_axes([0.05, 0.35, 0.9, 0.18])
    ax2.set_facecolor('#12122a')
    ax2.set_xlim(26, 174)
    ax2.set_ylim(0, 1)
    ax2.axis('off')
    ax2.set_title('CRD Domain Map (UniProt positions)', fontsize=14, 
                  fontweight='bold', color='white', pad=10)
    
    # Draw domain blocks
    for crd_name, (start, end) in CRD_DOMAINS.items():
        color = CRD_COLORS[crd_name]
        
        # Draw rectangle
        rect = mpatches.FancyBboxPatch(
            (start, 0.3), end - start, 0.4,
            boxstyle="round,pad=0.01",
            facecolor=color, alpha=0.7,
            edgecolor='white', linewidth=2,
            transform=ax2.transData
        )
        ax2.add_patch(rect)
        
        # Label
        ax2.text((start + end) / 2, 0.5, f'{crd_name}\n({start}-{end})', 
                fontsize=11, fontweight='bold', ha='center', va='center',
                color='white', fontfamily='monospace')
    
    # Add scale bar
    ax2.axhline(y=0.15, xmin=0, xmax=1, color='#444444', linewidth=1)
    for pos in range(30, 175, 10):
        x_norm = (pos - 26) / (173 - 26)
        ax2.axvline(x=pos, ymin=0.1, ymax=0.2, color='#444444', linewidth=1)
        ax2.text(pos, 0.05, str(pos), fontsize=8, ha='center', color='#666666')
    
    # ===== Panel 3: Statistics =====
    ax3 = fig.add_axes([0.05, 0.08, 0.4, 0.22])
    ax3.set_facecolor('#12122a')
    ax3.axis('off')
    ax3.set_title('Domain Statistics', fontsize=14, fontweight='bold', 
                  color='white', pad=10)
    
    # Count by region
    region_counts = {}
    cysteine_counts = {}
    for data in annotations.values():
        region = data['region']
        region_counts[region] = region_counts.get(region, 0) + 1
        if data['is_cysteine']:
            cysteine_counts[region] = cysteine_counts.get(region, 0) + 1
    
    y_pos = 0.85
    ax3.text(0.05, y_pos, f"{'Domain':<10} {'Length':<10} {'Cysteines':<12} {'% of ECD'}", 
            fontsize=10, color='#888888', fontfamily='monospace', fontweight='bold')
    y_pos -= 0.12
    
    for region in ['CRD1', 'CRD2', 'CRD3', 'Linker']:
        count = region_counts.get(region, 0)
        cys = cysteine_counts.get(region, 0)
        pct = count / len(sequence) * 100
        color = CRD_COLORS.get(region, '#666666')
        
        ax3.text(0.05, y_pos, f"{region:<10} {count:<10} {cys:<12} {pct:.1f}%", 
                fontsize=10, color=color, fontfamily='monospace')
        y_pos -= 0.12
    
    # Total
    total_cys = sum(cysteine_counts.values())
    ax3.text(0.05, y_pos - 0.05, f"Total cysteines: {total_cys} (form {total_cys//2} disulfide bonds)", 
            fontsize=9, color='#f1c40f', fontfamily='monospace')
    
    # ===== Panel 4: Biological context =====
    ax4 = fig.add_axes([0.5, 0.08, 0.45, 0.22])
    ax4.set_facecolor('#12122a')
    ax4.axis('off')
    ax4.set_title('Biological Context', fontsize=14, fontweight='bold', 
                  color='white', pad=10)
    
    info_text = """
Fas Receptor (CD95/TNFRSF6/APO-1)
━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
• Type I transmembrane protein
• Death receptor family member
• Mediates apoptosis signaling
• Binds Fas Ligand (FasL/CD178)

CRD Structure:
• Each CRD ~40 amino acids
• 6 cysteines per CRD
• 3 disulfide bonds per CRD
• Conserved TNFR fold
"""
    ax4.text(0.05, 0.95, info_text, fontsize=9, color='#aaaaaa',
            fontfamily='monospace', va='top', linespacing=1.3)
    
    # ===== Legend =====
    fig.text(0.05, 0.03, 
             '■ CRD1  ■ CRD2  ■ CRD3  ■ Linker  ▪ Cysteine (yellow highlight) | Source: UniProt P25445',
             fontsize=9, color='#666666', fontfamily='monospace')
    
    # Color the legend
    legend_colors = [('#e74c3c', 0.05), ('#3498db', 0.12), ('#2ecc71', 0.19), ('#95a5a6', 0.26)]
    for color, x in legend_colors:
        fig.text(x, 0.03, '■', fontsize=9, color=color, fontfamily='monospace')
    
    # Save
    plt.savefig(output_path, dpi=150, facecolor='#0a0a1a', edgecolor='none',
                bbox_inches='tight', pad_inches=0.3)
    plt.close()
    
    print(f"✓ Visualization saved: {output_path}")
    return output_path


def print_summary(sequence: str, annotations: dict):
    """Print text summary."""
    print("\n" + "=" * 70)
    print("FAS RECEPTOR ECD ANALYSIS")
    print("=" * 70)
    print(f"Source: UniProt P25445 (Fas/TNFRSF6)")
    print(f"Region: Extracellular Domain (residues 26-173)")
    print(f"Length: {len(sequence)} amino acids")
    print("-" * 70)
    
    # CRD breakdown
    print(f"\n{'Domain':<12} {'UniProt Pos':<15} {'Length':<10} {'Cysteines'}")
    print("-" * 50)
    
    for crd_name, (start, end) in CRD_DOMAINS.items():
        length = end - start + 1
        # Count cysteines in this CRD
        cys_count = sum(1 for i, data in annotations.items() 
                       if data['region'] == crd_name and data['is_cysteine'])
        print(f"{crd_name:<12} {start}-{end:<12} {length:<10} {cys_count}")
    
    # Total cysteines
    total_cys = sum(1 for data in annotations.values() if data['is_cysteine'])
    print("-" * 50)
    print(f"Total cysteines: {total_cys} → {total_cys//2} disulfide bonds")
    print("=" * 70 + "\n")


def main():
    """Main function."""
    import argparse
    parser = argparse.ArgumentParser(description='Fas ECD Analysis')
    parser.add_argument('--open', action='store_true', help='Open visualization')
    args = parser.parse_args()
    
    print("=" * 60)
    print("FAS RECEPTOR ECD SEQUENCE ANALYSIS")
    print("=" * 60)
    
    # Analyze
    annotations = analyze_fas_ecd(FAS_ECD)
    
    # Print summary
    print_summary(FAS_ECD, annotations)
    
    # Create visualization
    STRUCTURES_DIR.mkdir(exist_ok=True)
    output_path = STRUCTURES_DIR / "Fas_ECD_analysis.png"
    create_visualization(FAS_ECD, annotations, output_path)
    
    if args.open:
        import subprocess
        import sys
        if sys.platform == 'darwin':
            subprocess.Popen(['open', str(output_path)])
    
    print(f"\nTo view: open {output_path}")


if __name__ == '__main__':
    main()

