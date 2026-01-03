#!/usr/bin/env python3
"""
Fas Receptor Sequence Visualization with CRD Annotations - V3
- Distinct border for CRD1 not in PDB (cyan dashed)
- Periodic position labels in sequence

Sources:
- UniProt P25445: https://www.uniprot.org/uniprotkb/P25445
- PDB 3TJE: https://www.rcsb.org/structure/3TJE
"""

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import LinearSegmentedColormap
import numpy as np

# ============================================================================
# DATA
# ============================================================================

FAS_FULL_SEQUENCE = (
    "MLGIWTLLPLVLTSVARLSSKSVNAQVTDINSKGLELRKTVTTVETQNLEGLHHDGQFCH"
    "KPCPPGERKARDCTVNGDEPDCVPCQEGKEYTDKAHFSSKCRRCRLCDEGHGLEVEINCT"
    "RTQNTKCRCKPNFFCNSTVCEHCDPCTKCEHGIIKECTLTSNTKCKEEGSRSNLGWLCLL"
    "LLPIPLIVWVKRKEVQKTCRKHRKENQGSHESPTLNPETVAINLSDVDLSKYITTIAGVM"
    "TLSQVKGFVRKNGVNEAKIDEIKNDNVQDTAEQKVQLLRNWHQLHGKKEAYDTLIKDLKK"
    "ANLCTLAEKIQTIILKDITSDSENSNFRNEIQSLV"
)

PDB_START = 39
PDB_END = 147
PDB_MISSING_LOOP = list(range(132, 141))

CRDS = {
    'CRD1': (27, 66, '#FF6B6B'),
    'CRD2': (67, 107, '#4ECDC4'),
    'CRD3': (108, 147, '#FFE66D'),
}

CRD1_NOT_IN_PDB = list(range(27, 39))

# ============================================================================
# VISUALIZATION
# ============================================================================

def create_visualization():
    fig = plt.figure(figsize=(18, 14))
    
    # Background
    ax_bg = fig.add_axes([0, 0, 1, 1])
    gradient = np.linspace(0, 1, 256).reshape(1, -1)
    ax_bg.imshow(gradient, aspect='auto', cmap=LinearSegmentedColormap.from_list(
        'bg', ['#1a1a2e', '#16213e', '#0f3460', '#1a1a2e']), extent=[0, 1, 0, 1])
    ax_bg.axis('off')
    
    # Title
    fig.text(0.5, 0.95, 'FAS RECEPTOR (CD95) - CRD ANALYSIS', 
             ha='center', fontsize=24, fontweight='bold', color='#00FFD1')
    fig.text(0.5, 0.915, 'Cysteine-Rich Domains with PDB 3TJE Coverage Gaps',
             ha='center', fontsize=14, color='#FFFFFF', alpha=0.9)
    
    # =========================================================================
    # Panel 1: CRD Architecture
    # =========================================================================
    ax1 = fig.add_axes([0.05, 0.75, 0.9, 0.12])
    ax1.set_facecolor('none')
    ax1.set_xlim(0, 180)
    ax1.set_ylim(0, 2.5)
    
    for crd_name, (start, end, color) in CRDS.items():
        ax1.add_patch(mpatches.FancyBboxPatch(
            (start, 0.8), end-start+1, 0.8, boxstyle="round,pad=0.02",
            facecolor=color, edgecolor='white', linewidth=2, alpha=0.9
        ))
        ax1.text((start+end)/2, 1.2, crd_name, ha='center', va='center',
                fontsize=14, color='white', fontweight='bold')
        ax1.text((start+end)/2, 0.95, f'{start}-{end}', ha='center', va='center',
                fontsize=9, color='white', fontweight='bold')
    
    # CRD1 gap - CYAN dashed border
    ax1.add_patch(mpatches.FancyBboxPatch(
        (27, 0.8), 12, 0.8, boxstyle="round,pad=0.02",
        facecolor='none', edgecolor='#00FFFF', linewidth=4, linestyle='--'
    ))
    ax1.annotate('NOT IN PDB\n(27-38)', xy=(33, 0.8), xytext=(33, 0.2),
                ha='center', fontsize=9, color='#00FFFF', fontweight='bold',
                arrowprops=dict(arrowstyle='->', color='#00FFFF', lw=2))
    
    # Missing loop - grey
    ax1.add_patch(mpatches.FancyBboxPatch(
        (132, 0.8), 9, 0.8, boxstyle="round,pad=0.02",
        facecolor='#666666', edgecolor='white', linewidth=2, alpha=0.9
    ))
    ax1.annotate('MISSING LOOP\n(132-140)', xy=(136, 1.6), xytext=(136, 2.2),
                ha='center', fontsize=9, color='#888888', fontweight='bold',
                arrowprops=dict(arrowstyle='->', color='#888888', lw=2))
    
    ax1.annotate('', xy=(39, 0.75), xytext=(39, 0.4),
                arrowprops=dict(arrowstyle='->', color='#00FFD1', lw=2))
    ax1.text(39, 0.3, 'PDB\nStart', ha='center', fontsize=8, color='#00FFD1')
    
    ax1.annotate('', xy=(147, 0.75), xytext=(147, 0.4),
                arrowprops=dict(arrowstyle='->', color='#00FFD1', lw=2))
    ax1.text(147, 0.3, 'PDB\nEnd', ha='center', fontsize=8, color='#00FFD1')
    
    ax1.axis('off')
    
    # =========================================================================
    # Panel 2: Full Sequence Grid with Position Labels
    # =========================================================================
    ax2 = fig.add_axes([0.05, 0.28, 0.9, 0.44])
    ax2.set_facecolor('none')
    
    chars_per_row = 50
    num_rows = 7
    
    ax2.set_xlim(-3, chars_per_row + 3)
    ax2.set_ylim(-1, num_rows + 1.5)
    
    # Position labels every 10 residues
    label_interval = 10
    
    for i, aa in enumerate(FAS_FULL_SEQUENCE):
        row = i // chars_per_row
        col = i % chars_per_row
        pos = i + 1
        
        bg_color = '#2C3E50'
        text_color = '#666666'
        edge_color = 'none'
        edge_width = 0
        edge_style = '-'
        
        # Missing loop - GREY
        if pos in PDB_MISSING_LOOP:
            bg_color = '#666666'
            text_color = 'white'
            edge_color = 'white'
            edge_width = 1
        # CRD1 NOT in PDB - CYAN dashed border
        elif pos in CRD1_NOT_IN_PDB:
            bg_color = CRDS['CRD1'][2]
            text_color = 'white'
            edge_color = '#00FFFF'
            edge_width = 2.5
            edge_style = '--'
        else:
            for crd_name, (start, end, color) in CRDS.items():
                if start <= pos <= end:
                    bg_color = color
                    text_color = 'white'
                    edge_color = 'white'
                    edge_width = 0.5
                    break
        
        y_pos = num_rows - row - 0.5
        
        # Background circle
        circle = mpatches.Circle(
            (col, y_pos), 0.4, facecolor=bg_color, 
            edgecolor=edge_color, linewidth=edge_width, 
            linestyle=edge_style, alpha=0.9
        )
        ax2.add_patch(circle)
        
        # Amino acid letter
        ax2.text(col, y_pos, aa, ha='center', va='center',
                fontsize=8, color=text_color, fontfamily='monospace', fontweight='bold')
        
        # Position labels every 10 residues - elegant small label below
        if pos % label_interval == 0:
            ax2.text(col, y_pos - 0.55, str(pos), ha='center', va='top',
                    fontsize=6, color='#00FFD1', fontweight='bold', alpha=0.8)
            # Small tick mark
            ax2.plot([col, col], [y_pos - 0.42, y_pos - 0.48], 
                    color='#00FFD1', linewidth=1, alpha=0.6)
    
    # Row start/end labels
    for row in range(num_rows):
        start_pos = row * chars_per_row + 1
        end_pos = min((row + 1) * chars_per_row, len(FAS_FULL_SEQUENCE))
        ax2.text(-2, num_rows - row - 0.5, f'{start_pos}', ha='right', va='center',
                fontsize=9, color='#00FFD1', fontweight='bold')
        ax2.text(chars_per_row + 1.5, num_rows - row - 0.5, f'{end_pos}', ha='left', va='center',
                fontsize=9, color='#00FFD1', fontweight='bold')
    
    ax2.set_title('FULL SEQUENCE (335 aa) - Position markers every 10 residues', 
                  color='white', fontsize=14, fontweight='bold', pad=15)
    ax2.axis('off')
    
    # =========================================================================
    # Panel 3: Legend
    # =========================================================================
    ax3 = fig.add_axes([0.05, 0.14, 0.9, 0.12])
    ax3.set_facecolor('none')
    ax3.set_xlim(0, 10)
    ax3.set_ylim(0, 2)
    
    legend_items = [
        (CRDS['CRD1'][2], 'white', '-', 'CRD1 (27-66)', 'In PDB'),
        (CRDS['CRD2'][2], 'white', '-', 'CRD2 (67-107)', 'In PDB'),
        (CRDS['CRD3'][2], 'white', '-', 'CRD3 (108-147)', 'Partial'),
        (CRDS['CRD1'][2], '#00FFFF', '--', 'CRD1 NOT in PDB', '27-38'),
        ('#666666', 'white', '-', 'Missing loop', '132-140'),
        ('#2C3E50', '#444444', '-', 'Not crystallized', 'TM + IC'),
    ]
    
    for i, (bg, edge, style, label, desc) in enumerate(legend_items):
        x = 0.3 + (i % 3) * 3.2
        y = 1.4 if i < 3 else 0.6
        
        ax3.add_patch(mpatches.FancyBboxPatch(
            (x, y - 0.15), 0.35, 0.35, boxstyle="round,pad=0.02",
            facecolor=bg, edgecolor=edge, linewidth=2.5 if style == '--' else 1, 
            linestyle=style
        ))
        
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
        "SOURCES: UniProt P25445 | PDB 3TJE (2.30A) | "
        "CRD refs: Banner et al. Cell 1993"
    )
    ax4.text(5, 1, sources_text, ha='center', va='center', 
             color='#00FFD1', fontsize=10, fontweight='bold',
             bbox=dict(boxstyle='round,pad=0.5', facecolor='#0f3460', 
                      edgecolor='#00FFD1', linewidth=2))
    ax4.axis('off')
    
    # Save
    output_path = '../structures/Fas_CRD_analysis_v3.png'
    plt.savefig(output_path, dpi=200, facecolor='#1a1a2e', 
                edgecolor='none', bbox_inches='tight')
    print(f"Saved: {output_path}")
    
    plt.show()
    return output_path


if __name__ == '__main__':
    print("=" * 70)
    print("FAS RECEPTOR CRD VISUALIZATION V3")
    print("=" * 70)
    create_visualization()

