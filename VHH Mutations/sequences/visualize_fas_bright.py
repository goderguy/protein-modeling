#!/usr/bin/env python3
"""
Fas Receptor Sequence Visualization with CRD Annotations
Bright, energetic UI design

Sources:
- UniProt P25445: https://www.uniprot.org/uniprotkb/P25445
- PDB 3TJE: https://www.rcsb.org/structure/3TJE
- CRD domains: Banner et al., Cell 1993; Papoff et al., J Biol Chem 1999
"""

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import LinearSegmentedColormap
import numpy as np

# ============================================================================
# DATA SOURCES
# ============================================================================

# Source: UniProt P25445 (Human Fas receptor / TNFRSF6 / CD95)
FAS_FULL_SEQUENCE = (
    "MLGIWTLLPLVLTSVARLSSKSVNAQVTDINSKGLELRKTVTTVETQNLEGLHHDGQFCH"
    "KPCPPGERKARDCTVNGDEPDCVPCQEGKEYTDKAHFSSKCRRCRLCDEGHGLEVEINCT"
    "RTQNTKCRCKPNFFCNSTVCEHCDPCTKCEHGIIKECTLTSNTKCKEEGSRSNLGWLCLL"
    "LLPIPLIVWVKRKEVQKTCRKHRKENQGSHESPTLNPETVAINLSDVDLSKYITTIAGVM"
    "TLSQVKGFVRKNGVNEAKIDEIKNDNVQDTAEQKVQLLRNWHQLHGKKEAYDTLIKDLKK"
    "ANLCTLAEKIQTIILKDITSDSENSNFRNEIQSLV"
)

# PDB 3TJE Chain F coverage
PDB_START = 39
PDB_END = 147
PDB_MISSING = list(range(132, 141))

# Cysteine-Rich Domains (CRDs) - Source: UniProt P25445 + TNFR superfamily structure
# Reference: Banner et al., Cell 1993; Naismith & Sprang, Trends Biochem Sci 1998
CRDS = {
    'CRD1': (27, 66, '#FF6B6B'),    # Coral red
    'CRD2': (67, 107, '#4ECDC4'),   # Teal
    'CRD3': (108, 147, '#FFE66D'),  # Yellow
}

# Domain structure
DOMAINS = {
    'Signal': (1, 25, '#95A5A6'),
    'Extracellular': (26, 173, '#3498DB'),
    'TM': (174, 190, '#9B59B6'),
    'Intracellular': (191, 335, '#E74C3C'),
}

# ============================================================================
# BRIGHT VISUALIZATION
# ============================================================================

def create_bright_visualization():
    # Create figure with gradient background
    fig = plt.figure(figsize=(18, 14))
    
    # Bright gradient background
    ax_bg = fig.add_axes([0, 0, 1, 1])
    gradient = np.linspace(0, 1, 256).reshape(1, -1)
    gradient = np.vstack((gradient, gradient))
    ax_bg.imshow(gradient, aspect='auto', cmap=LinearSegmentedColormap.from_list(
        'bg', ['#1a1a2e', '#16213e', '#0f3460', '#1a1a2e']), extent=[0, 1, 0, 1])
    ax_bg.axis('off')
    
    # Main title with glow effect
    fig.text(0.5, 0.95, '⚡ FAS RECEPTOR (CD95) SEQUENCE ANALYSIS ⚡', 
             ha='center', fontsize=24, fontweight='bold', color='#00FFD1',
             fontfamily='sans-serif')
    fig.text(0.5, 0.915, 'Cysteine-Rich Domains (CRDs) & Crystal Structure Coverage',
             ha='center', fontsize=14, color='#FFFFFF', alpha=0.9)
    
    # =========================================================================
    # Panel 1: CRD Architecture (Top)
    # =========================================================================
    ax1 = fig.add_axes([0.05, 0.75, 0.9, 0.12])
    ax1.set_facecolor('none')
    ax1.set_xlim(0, 180)
    ax1.set_ylim(0, 2)
    
    # Draw extracellular domain bar
    ax1.add_patch(mpatches.FancyBboxPatch(
        (25, 0.8), 150, 0.8, boxstyle="round,pad=0.02",
        facecolor='#2C3E50', edgecolor='#00FFD1', linewidth=2, alpha=0.5
    ))
    
    # Draw CRD domains with bright colors
    for crd_name, (start, end, color) in CRDS.items():
        # Glowing effect
        for offset in [3, 2, 1]:
            ax1.add_patch(mpatches.FancyBboxPatch(
                (start-offset, 0.8-offset*0.05), end-start+1+offset*2, 0.8+offset*0.1,
                boxstyle="round,pad=0.02", facecolor=color, alpha=0.1, edgecolor='none'
            ))
        
        # Main box
        ax1.add_patch(mpatches.FancyBboxPatch(
            (start, 0.8), end-start+1, 0.8, boxstyle="round,pad=0.02",
            facecolor=color, edgecolor='white', linewidth=2, alpha=0.9
        ))
        
        # Label
        ax1.text((start+end)/2, 1.2, crd_name, ha='center', va='center',
                fontsize=14, color='white', fontweight='bold',
                bbox=dict(boxstyle='round', facecolor=color, edgecolor='none', alpha=0.8))
        ax1.text((start+end)/2, 0.95, f'{start}-{end}', ha='center', va='center',
                fontsize=9, color='white', fontweight='bold')
    
    ax1.text(100, 0.3, 'EXTRACELLULAR DOMAIN', ha='center', fontsize=10, 
             color='#00FFD1', fontweight='bold')
    ax1.axis('off')
    
    # =========================================================================
    # Panel 2: Full Sequence Grid
    # =========================================================================
    ax2 = fig.add_axes([0.05, 0.28, 0.9, 0.44])
    ax2.set_facecolor('none')
    
    chars_per_row = 50
    num_rows = 7
    
    ax2.set_xlim(-3, chars_per_row + 3)
    ax2.set_ylim(-0.5, num_rows + 1)
    
    for i, aa in enumerate(FAS_FULL_SEQUENCE):
        row = i // chars_per_row
        col = i % chars_per_row
        pos = i + 1
        
        # Determine color based on CRD membership
        bg_color = '#1a1a2e'
        text_color = '#666666'
        glow = False
        
        # Check CRD membership
        for crd_name, (start, end, color) in CRDS.items():
            if start <= pos <= end:
                bg_color = color
                text_color = 'white'
                glow = True
                break
        
        # Check PDB coverage
        if pos >= PDB_START and pos <= PDB_END:
            if pos not in [p for _, (s, e, _) in CRDS.items() for p in range(s, e+1)]:
                bg_color = '#27AE60'
                text_color = 'white'
            if pos in PDB_MISSING:
                bg_color = '#E74C3C'
                text_color = 'white'
        
        y_pos = num_rows - row - 0.5
        
        # Glow effect for CRD residues
        if glow:
            for offset in [0.15, 0.1, 0.05]:
                ax2.add_patch(mpatches.Circle(
                    (col, y_pos), 0.4 + offset, facecolor=bg_color, 
                    alpha=0.15, edgecolor='none'
                ))
        
        # Background circle
        ax2.add_patch(mpatches.Circle(
            (col, y_pos), 0.4, facecolor=bg_color, 
            edgecolor='white' if glow else 'none', linewidth=0.5, alpha=0.9
        ))
        
        # Amino acid letter
        ax2.text(col, y_pos, aa, ha='center', va='center',
                fontsize=8, color=text_color, fontfamily='monospace', fontweight='bold')
    
    # Row labels
    for row in range(num_rows):
        start_pos = row * chars_per_row + 1
        end_pos = min((row + 1) * chars_per_row, len(FAS_FULL_SEQUENCE))
        ax2.text(-2, num_rows - row - 0.5, f'{start_pos}', ha='right', va='center',
                fontsize=9, color='#00FFD1', fontweight='bold')
        ax2.text(chars_per_row + 1.5, num_rows - row - 0.5, f'{end_pos}', ha='left', va='center',
                fontsize=9, color='#00FFD1', fontweight='bold')
    
    ax2.set_title('FULL SEQUENCE (335 aa) WITH CRD ANNOTATIONS', 
                  color='white', fontsize=14, fontweight='bold', pad=15)
    ax2.axis('off')
    
    # =========================================================================
    # Panel 3: Legend
    # =========================================================================
    ax3 = fig.add_axes([0.05, 0.14, 0.9, 0.12])
    ax3.set_facecolor('none')
    ax3.set_xlim(0, 10)
    ax3.set_ylim(0, 2)
    
    # CRD Legend
    legend_items = [
        (CRDS['CRD1'][2], 'CRD1 (27-66)', 'FasL binding'),
        (CRDS['CRD2'][2], 'CRD2 (67-107)', 'FasL binding'),
        (CRDS['CRD3'][2], 'CRD3 (108-147)', 'FasL binding'),
        ('#27AE60', 'In PDB 3TJE', '100 residues'),
        ('#E74C3C', 'Missing loop', '132-140'),
        ('#1a1a2e', 'Not crystallized', 'TM + IC'),
    ]
    
    for i, (color, label, desc) in enumerate(legend_items):
        x = 0.3 + (i % 3) * 3.2
        y = 1.4 if i < 3 else 0.6
        
        # Colored box
        ax3.add_patch(mpatches.FancyBboxPatch(
            (x, y - 0.15), 0.35, 0.35, boxstyle="round,pad=0.02",
            facecolor=color, edgecolor='white', linewidth=1
        ))
        
        # Labels
        ax3.text(x + 0.5, y + 0.05, label, va='center', color='white', 
                fontsize=10, fontweight='bold')
        ax3.text(x + 0.5, y - 0.15, desc, va='center', color='#888888', fontsize=8)
    
    ax3.axis('off')
    
    # =========================================================================
    # Panel 4: Sources
    # =========================================================================
    ax4 = fig.add_axes([0.05, 0.02, 0.9, 0.1])
    ax4.set_facecolor('none')
    ax4.set_xlim(0, 10)
    ax4.set_ylim(0, 2)
    
    sources_text = (
        "📚 SOURCES: UniProt P25445 (uniprot.org/uniprotkb/P25445) | "
        "PDB 3TJE 2.30Å (rcsb.org/structure/3TJE) | "
        "CRD refs: Banner et al., Cell 1993; Naismith & Sprang, TIBS 1998"
    )
    ax4.text(5, 1, sources_text, ha='center', va='center', 
             color='#00FFD1', fontsize=9, fontweight='bold',
             bbox=dict(boxstyle='round,pad=0.5', facecolor='#0f3460', 
                      edgecolor='#00FFD1', linewidth=2))
    ax4.axis('off')
    
    # Save
    output_path = '../structures/Fas_CRD_analysis_bright.png'
    plt.savefig(output_path, dpi=200, facecolor='#1a1a2e', 
                edgecolor='none', bbox_inches='tight')
    print(f"✨ Saved: {output_path}")
    
    plt.show()
    return output_path


if __name__ == '__main__':
    print("=" * 70)
    print("⚡ FAS RECEPTOR CRD VISUALIZATION ⚡")
    print("=" * 70)
    create_bright_visualization()

