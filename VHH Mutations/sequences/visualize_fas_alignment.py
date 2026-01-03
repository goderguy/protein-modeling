#!/usr/bin/env python3
"""
Fas Receptor Sequence Alignment Visualization
Shows UniProt sequence vs PDB 3TJE coverage with gaps

Sources:
- UniProt P25445: https://www.uniprot.org/uniprotkb/P25445
- PDB 3TJE: https://www.rcsb.org/structure/3TJE
"""

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

# ============================================================================
# DATA SOURCES
# ============================================================================

# Source: UniProt P25445 (Human Fas receptor / TNFRSF6 / CD95)
# URL: https://www.uniprot.org/uniprotkb/P25445
FAS_FULL_SEQUENCE = (
    "MLGIWTLLPLVLTSVARLSSKSVNAQVTDINSKGLELRKTVTTVETQNLEGLHHDGQFCH"
    "KPCPPGERKARDCTVNGDEPDCVPCQEGKEYTDKAHFSSKCRRCRLCDEGHGLEVEINCT"
    "RTQNTKCRCKPNFFCNSTVCEHCDPCTKCEHGIIKECTLTSNTKCKEEGSRSNLGWLCLL"
    "LLPIPLIVWVKRKEVQKTCRKHRKENQGSHESPTLNPETVAINLSDVDLSKYITTIAGVM"
    "TLSQVKGFVRKNGVNEAKIDEIKNDNVQDTAEQKVQLLRNWHQLHGKKEAYDTLIKDLKK"
    "ANLCTLAEKIQTIILKDITSDSENSNFRNEIQSLV"
)

# Source: PDB 3TJE Chain F
# URL: https://www.rcsb.org/structure/3TJE
# Title: "Crystal structure of Fas receptor extracellular domain in complex with Fab E09"
# Resolution: 2.30 Å
# Deposited: 2011-08-24
PDB_3TJE_START = 39
PDB_3TJE_END = 147
PDB_3TJE_MISSING = list(range(132, 141))  # Residues 132-140 have no electron density

# Domain annotations (Source: UniProt P25445 feature annotations)
DOMAINS = {
    'Signal peptide': (1, 25),
    'Extracellular': (26, 173),
    'Transmembrane': (174, 190),
    'Intracellular': (191, 335),
}

# ============================================================================
# VISUALIZATION
# ============================================================================

def create_alignment_figure():
    fig, axes = plt.subplots(4, 1, figsize=(16, 12), 
                              gridspec_kw={'height_ratios': [1, 2, 2, 1]})
    fig.patch.set_facecolor('#1a1a2e')
    
    # Title
    fig.suptitle('Fas Receptor (CD95) Sequence Coverage Analysis', 
                 fontsize=18, fontweight='bold', color='white', y=0.96)
    
    # =========================================================================
    # Panel 1: Domain Architecture
    # =========================================================================
    ax1 = axes[0]
    ax1.set_facecolor('#16213e')
    ax1.set_xlim(0, 335)
    ax1.set_ylim(0, 1)
    
    domain_colors = {
        'Signal peptide': '#888888',
        'Extracellular': '#3498db',
        'Transmembrane': '#9b59b6',
        'Intracellular': '#e74c3c',
    }
    
    for domain, (start, end) in DOMAINS.items():
        rect = mpatches.FancyBboxPatch(
            (start-1, 0.3), end-start+1, 0.4,
            boxstyle="round,pad=0.01",
            facecolor=domain_colors[domain],
            edgecolor='white',
            linewidth=1
        )
        ax1.add_patch(rect)
        ax1.text((start+end)/2, 0.5, domain, ha='center', va='center',
                fontsize=9, color='white', fontweight='bold')
    
    ax1.set_title('Domain Architecture (UniProt P25445)', color='white', fontsize=12, pad=10)
    ax1.axis('off')
    
    # =========================================================================
    # Panel 2: Full Sequence with PDB Coverage
    # =========================================================================
    ax2 = axes[1]
    ax2.set_facecolor('#16213e')
    
    # Parameters
    chars_per_row = 60
    num_rows = (len(FAS_FULL_SEQUENCE) + chars_per_row - 1) // chars_per_row
    
    ax2.set_xlim(-5, chars_per_row + 5)
    ax2.set_ylim(-0.5, num_rows + 0.5)
    
    for i, aa in enumerate(FAS_FULL_SEQUENCE):
        row = i // chars_per_row
        col = i % chars_per_row
        pos = i + 1
        
        # Determine color based on coverage
        if pos >= PDB_3TJE_START and pos <= PDB_3TJE_END:
            if pos in PDB_3TJE_MISSING:
                color = '#e74c3c'  # Red - missing in PDB
                bg_color = '#e74c3c'
            else:
                color = 'white'
                bg_color = '#27ae60'  # Green - in PDB
        else:
            color = '#666666'
            bg_color = '#2c3e50'  # Dark - not in PDB
        
        # Draw background
        rect = mpatches.Rectangle(
            (col - 0.4, num_rows - row - 1 - 0.35), 0.8, 0.7,
            facecolor=bg_color, edgecolor='none', alpha=0.8
        )
        ax2.add_patch(rect)
        
        # Draw amino acid
        ax2.text(col, num_rows - row - 1, aa, ha='center', va='center',
                fontsize=7, color=color, fontfamily='monospace', fontweight='bold')
    
    # Row labels
    for row in range(num_rows):
        start_pos = row * chars_per_row + 1
        ax2.text(-3, num_rows - row - 1, str(start_pos), ha='right', va='center',
                fontsize=8, color='#888888')
    
    ax2.set_title('Full Sequence with PDB 3TJE Coverage', color='white', fontsize=12, pad=10)
    ax2.axis('off')
    
    # =========================================================================
    # Panel 3: Coverage Bar
    # =========================================================================
    ax3 = axes[2]
    ax3.set_facecolor('#16213e')
    ax3.set_xlim(0, 335)
    ax3.set_ylim(0, 3)
    
    # Full sequence bar
    ax3.add_patch(mpatches.Rectangle((0, 2), 335, 0.6, facecolor='#2c3e50', edgecolor='white'))
    ax3.text(167.5, 2.3, 'UniProt P25445 (335 aa)', ha='center', va='center', 
             color='white', fontsize=10, fontweight='bold')
    
    # PDB coverage bar
    for pos in range(1, 336):
        if pos >= PDB_3TJE_START and pos <= PDB_3TJE_END:
            if pos in PDB_3TJE_MISSING:
                color = '#e74c3c'  # Missing
            else:
                color = '#27ae60'  # Present
        else:
            color = '#2c3e50'  # Not covered
        
        ax3.add_patch(mpatches.Rectangle((pos-1, 0.7), 1, 0.6, 
                                          facecolor=color, edgecolor='none'))
    
    ax3.add_patch(mpatches.Rectangle((0, 0.7), 335, 0.6, 
                                      facecolor='none', edgecolor='white', linewidth=1))
    ax3.text(167.5, 1, 'PDB 3TJE Chain F', ha='center', va='center',
             color='white', fontsize=10, fontweight='bold')
    
    # Annotations
    ax3.annotate('', xy=(PDB_3TJE_START, 0.6), xytext=(PDB_3TJE_START, 0.2),
                arrowprops=dict(arrowstyle='->', color='white'))
    ax3.text(PDB_3TJE_START, 0.1, f'Start: {PDB_3TJE_START}', ha='center', va='top',
            color='white', fontsize=8)
    
    ax3.annotate('', xy=(PDB_3TJE_END, 0.6), xytext=(PDB_3TJE_END, 0.2),
                arrowprops=dict(arrowstyle='->', color='white'))
    ax3.text(PDB_3TJE_END, 0.1, f'End: {PDB_3TJE_END}', ha='center', va='top',
            color='white', fontsize=8)
    
    # Gap annotation
    gap_center = (132 + 140) / 2
    ax3.annotate('Gap\n132-140', xy=(gap_center, 0.7), xytext=(gap_center, 0.2),
                ha='center', va='top', color='#e74c3c', fontsize=8,
                arrowprops=dict(arrowstyle='->', color='#e74c3c'))
    
    ax3.set_title('Sequence Coverage Comparison', color='white', fontsize=12, pad=10)
    ax3.axis('off')
    
    # =========================================================================
    # Panel 4: Legend and Sources
    # =========================================================================
    ax4 = axes[3]
    ax4.set_facecolor('#16213e')
    ax4.set_xlim(0, 10)
    ax4.set_ylim(0, 2)
    
    # Legend
    legend_items = [
        ('#27ae60', 'In PDB 3TJE (100 residues)'),
        ('#e74c3c', 'Missing in PDB - no electron density (9 residues)'),
        ('#2c3e50', 'Not crystallized (226 residues)'),
    ]
    
    for i, (color, label) in enumerate(legend_items):
        x = 0.5 + i * 3.3
        ax4.add_patch(mpatches.Rectangle((x, 1.2), 0.4, 0.4, facecolor=color, edgecolor='white'))
        ax4.text(x + 0.6, 1.4, label, va='center', color='white', fontsize=9)
    
    # Sources
    sources = [
        "SOURCES:",
        "• UniProt P25445: https://www.uniprot.org/uniprotkb/P25445",
        "• PDB 3TJE: https://www.rcsb.org/structure/3TJE (Resolution: 2.30 Å, Deposited: 2011-08-24)",
        "• Reference: Fas receptor extracellular domain in complex with Fab E09"
    ]
    
    for i, text in enumerate(sources):
        ax4.text(0.3, 0.7 - i*0.2, text, va='center', color='#aaaaaa', fontsize=8,
                fontweight='bold' if i == 0 else 'normal')
    
    ax4.axis('off')
    
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    
    # Save
    output_path = '../structures/Fas_sequence_alignment.png'
    plt.savefig(output_path, dpi=150, facecolor='#1a1a2e', 
                edgecolor='none', bbox_inches='tight')
    print(f"Saved: {output_path}")
    
    plt.show()
    
    return output_path


if __name__ == '__main__':
    print("=" * 70)
    print("FAS RECEPTOR SEQUENCE ALIGNMENT VISUALIZATION")
    print("=" * 70)
    print()
    print("SOURCES:")
    print("  UniProt: P25445 (https://www.uniprot.org/uniprotkb/P25445)")
    print("  PDB:     3TJE   (https://www.rcsb.org/structure/3TJE)")
    print()
    create_alignment_figure()

