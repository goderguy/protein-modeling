#!/usr/bin/env python3
"""
VHH/Nanobody Sequence Annotation Tool

Identifies CDR and Framework regions in VHH sequences using IMGT numbering.
Generates colored sequence diagrams for visualization.

Usage:
    python annotate_vhh.py --sequence "QVQLVESGGGLVQPGG..."
    python annotate_vhh.py --fasta input.fasta
    python annotate_vhh.py --sequence "..." --output my_vhh.png
"""

import argparse
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

try:
    from anarcii import Anarcii
except ImportError:
    print("ERROR: anarcii is not installed.")
    print("Install with: pip install anarcii")
    sys.exit(1)


# IMGT region definitions (positions are inclusive)
IMGT_REGIONS = {
    'FR1':  (1, 26),
    'CDR1': (27, 38),
    'FR2':  (39, 55),
    'CDR2': (56, 65),
    'FR3':  (66, 104),
    'CDR3': (105, 117),
    'FR4':  (118, 128),
}

# Color scheme for regions
REGION_COLORS = {
    'FR1':  '#4A90D9',   # Blue
    'CDR1': '#E74C3C',   # Red
    'FR2':  '#5DADE2',   # Light blue
    'CDR2': '#E67E22',   # Orange
    'FR3':  '#3498DB',   # Medium blue
    'CDR3': '#C0392B',   # Dark red
    'FR4':  '#2980B9',   # Steel blue
}

REGION_LABELS = {
    'FR1': 'Framework 1',
    'CDR1': 'CDR1',
    'FR2': 'Framework 2',
    'CDR2': 'CDR2',
    'FR3': 'Framework 3',
    'CDR3': 'CDR3',
    'FR4': 'Framework 4',
}


def clean_sequence(sequence: str) -> str:
    """Remove whitespace and validate amino acid sequence."""
    # Remove all whitespace and newlines
    cleaned = ''.join(sequence.split())
    # Convert to uppercase
    cleaned = cleaned.upper()
    # Validate - only standard amino acids
    valid_aa = set('ACDEFGHIKLMNPQRSTVWY')
    invalid = set(cleaned) - valid_aa
    if invalid:
        print(f"Warning: Removing invalid characters: {invalid}")
        cleaned = ''.join(c for c in cleaned if c in valid_aa)
    return cleaned


def read_fasta(fasta_path: str) -> List[Tuple[str, str]]:
    """Read sequences from a FASTA file."""
    sequences = []
    current_header = None
    current_seq = []
    
    with open(fasta_path, 'r') as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if current_header is not None:
                    sequences.append((current_header, ''.join(current_seq)))
                current_header = line[1:]  # Remove '>'
                current_seq = []
            else:
                current_seq.append(line)
        
        # Don't forget the last sequence
        if current_header is not None:
            sequences.append((current_header, ''.join(current_seq)))
    
    return sequences


def get_region_for_position(imgt_num: int) -> str:
    """Determine which region an IMGT position belongs to."""
    for region_name, (start, end) in IMGT_REGIONS.items():
        if start <= imgt_num <= end:
            return region_name
    return 'Unknown'


def annotate_vhh(sequence: str, name: str = "VHH") -> Dict:
    """
    Annotate a VHH sequence with IMGT numbering.
    
    Args:
        sequence: Amino acid sequence string
        name: Optional name for the sequence
        
    Returns:
        Dictionary containing annotated regions and metadata
    """
    cleaned_seq = clean_sequence(sequence)
    
    if len(cleaned_seq) < 80:
        raise ValueError(f"Sequence too short ({len(cleaned_seq)} aa). VHH sequences are typically 110-130 aa.")
    
    print(f"\n{'='*60}")
    print(f"Annotating: {name}")
    print(f"Sequence length: {len(cleaned_seq)} amino acids")
    print(f"{'='*60}")
    
    # Use anarcii to apply IMGT numbering
    anarci = Anarcii(seq_type='antibody', verbose=False)
    results = anarci.number([(name, cleaned_seq)])
    
    if name not in results:
        raise ValueError(f"Could not number sequence: No result returned")
    
    result = results[name]
    
    if result['error']:
        raise ValueError(f"Could not number sequence: {result['error']}")
    
    numbering = result['numbering']
    chain_type = result['chain_type']
    
    print(f"Chain type detected: {chain_type}")
    print(f"Numbering scheme: {result['scheme']}")
    
    # Extract regions from numbering
    regions = {
        'FR1': [],
        'CDR1': [],
        'FR2': [],
        'CDR2': [],
        'FR3': [],
        'CDR3': [],
        'FR4': [],
    }
    
    numbered_seq = []
    region_assignments = []
    
    for (pos_num, insertion), aa in numbering:
        if aa == '-':  # Skip gaps
            continue
        
        region = get_region_for_position(pos_num)
        regions[region].append(aa)
        numbered_seq.append((pos_num, insertion.strip(), aa))
        region_assignments.append(region)
    
    # Convert lists to strings
    for region_name in regions:
        regions[region_name] = ''.join(regions[region_name])
    
    # Print annotation summary
    print("\n--- Region Summary (IMGT Numbering) ---")
    total_len = 0
    for region_name in ['FR1', 'CDR1', 'FR2', 'CDR2', 'FR3', 'CDR3', 'FR4']:
        seq = regions[region_name]
        if seq:
            start, end = IMGT_REGIONS[region_name]
            print(f"{region_name:6} (IMGT {start:3}-{end:3}): {seq} [{len(seq)} aa]")
            total_len += len(seq)
    print(f"\nTotal annotated: {total_len} aa")
    
    # Calculate CDR lengths (important for VHH characterization)
    print("\n--- CDR Characteristics ---")
    for cdr in ['CDR1', 'CDR2', 'CDR3']:
        seq = regions[cdr]
        if seq:
            print(f"{cdr} length: {len(seq)} aa")
    
    return {
        'name': name,
        'sequence': cleaned_seq,
        'regions': regions,
        'numbered_sequence': numbered_seq,
        'region_assignments': region_assignments,
        'chain_type': chain_type,
        'numbering': numbering,
    }


def create_visualization(annotation: Dict, output_path: Optional[str] = None, 
                         show: bool = True) -> None:
    """
    Create a colored sequence diagram visualization.
    
    Args:
        annotation: Output from annotate_vhh()
        output_path: Path to save PNG (optional)
        show: Whether to display the plot
    """
    regions = annotation['regions']
    name = annotation['name']
    
    # Build the full sequence with region assignments
    full_seq = []
    colors = []
    
    for region_name in ['FR1', 'CDR1', 'FR2', 'CDR2', 'FR3', 'CDR3', 'FR4']:
        seq = regions[region_name]
        if seq:
            for aa in seq:
                full_seq.append(aa)
                colors.append(REGION_COLORS[region_name])
    
    if not full_seq:
        print("Error: No sequence to visualize")
        return
    
    # Create figure
    fig = plt.figure(figsize=(16, 8), facecolor='#1a1a2e')
    
    # Main title
    fig.suptitle(f'VHH Sequence Annotation: {name}', 
                 fontsize=18, fontweight='bold', color='white', y=0.95)
    
    # Create axes for sequence display
    ax_seq = fig.add_axes([0.05, 0.35, 0.9, 0.45])
    ax_seq.set_facecolor('#16213e')
    
    # Parameters for sequence display
    chars_per_row = 50
    num_rows = (len(full_seq) + chars_per_row - 1) // chars_per_row
    row_height = 1.0 / (num_rows + 1)
    char_width = 1.0 / (chars_per_row + 5)
    
    # Draw sequence with colored backgrounds
    for i, (aa, color) in enumerate(zip(full_seq, colors)):
        row = i // chars_per_row
        col = i % chars_per_row
        
        x = (col + 3) * char_width
        y = 1 - (row + 1) * row_height
        
        # Draw colored rectangle behind amino acid
        rect = mpatches.FancyBboxPatch(
            (x - 0.008, y - 0.015), 
            char_width * 0.9, 
            row_height * 0.6,
            boxstyle="round,pad=0.002,rounding_size=0.01",
            facecolor=color,
            edgecolor='none',
            alpha=0.85
        )
        ax_seq.add_patch(rect)
        
        # Draw amino acid letter
        ax_seq.text(x, y, aa, fontsize=9, fontfamily='monospace',
                   color='white', fontweight='bold',
                   ha='center', va='center')
        
        # Position numbers every 10 residues
        if (i + 1) % 10 == 0:
            ax_seq.text(x, y + row_height * 0.5, str(i + 1), 
                       fontsize=7, color='#888888', ha='center', va='center')
    
    # Row position labels
    for row in range(num_rows):
        y = 1 - (row + 1) * row_height
        start_pos = row * chars_per_row + 1
        ax_seq.text(char_width * 1.5, y, str(start_pos), 
                   fontsize=8, color='#888888', ha='right', va='center')
    
    ax_seq.set_xlim(0, 1)
    ax_seq.set_ylim(0, 1)
    ax_seq.axis('off')
    
    # Create legend axes
    ax_legend = fig.add_axes([0.05, 0.08, 0.9, 0.2])
    ax_legend.set_facecolor('#1a1a2e')
    
    # Draw region boxes with info
    box_width = 0.12
    gap = 0.015
    start_x = 0.05
    
    region_order = ['FR1', 'CDR1', 'FR2', 'CDR2', 'FR3', 'CDR3', 'FR4']
    
    for i, region_name in enumerate(region_order):
        x = start_x + i * (box_width + gap)
        seq = regions[region_name]
        color = REGION_COLORS[region_name]
        
        # Region box
        rect = mpatches.FancyBboxPatch(
            (x, 0.3), box_width, 0.5,
            boxstyle="round,pad=0.01,rounding_size=0.02",
            facecolor=color,
            edgecolor='white',
            linewidth=1,
            alpha=0.9
        )
        ax_legend.add_patch(rect)
        
        # Region name
        is_cdr = 'CDR' in region_name
        label = region_name
        ax_legend.text(x + box_width/2, 0.65, label,
                      fontsize=11 if is_cdr else 9, 
                      fontweight='bold',
                      color='white', ha='center', va='center')
        
        # Length info
        length = len(seq) if seq else 0
        ax_legend.text(x + box_width/2, 0.42, f'{length} aa',
                      fontsize=9, color='white', ha='center', va='center',
                      alpha=0.9)
        
        # IMGT positions
        start, end = IMGT_REGIONS[region_name]
        ax_legend.text(x + box_width/2, 0.15, f'IMGT {start}-{end}',
                      fontsize=7, color='#aaaaaa', ha='center', va='center')
    
    ax_legend.set_xlim(0, 1)
    ax_legend.set_ylim(0, 1)
    ax_legend.axis('off')
    
    # CDR sequences text box
    cdr_info = []
    for cdr in ['CDR1', 'CDR2', 'CDR3']:
        seq = regions[cdr]
        if seq:
            cdr_info.append(f"{cdr}: {seq}")
    
    if cdr_info:
        cdr_text = "  |  ".join(cdr_info)
        fig.text(0.5, 0.02, cdr_text, fontsize=10, fontfamily='monospace',
                color='#cccccc', ha='center', va='bottom',
                bbox=dict(boxstyle='round', facecolor='#16213e', edgecolor='#333355'))
    
    # Skip tight_layout for custom axes positioning
    # plt.tight_layout(rect=[0, 0.05, 1, 0.93])
    
    # Save if output path provided
    if output_path:
        output_file = Path(output_path)
        output_file.parent.mkdir(parents=True, exist_ok=True)
        plt.savefig(output_file, dpi=150, facecolor='#1a1a2e', 
                   edgecolor='none', bbox_inches='tight')
        print(f"\nVisualization saved to: {output_file}")
    
    if show:
        plt.show()
    else:
        plt.close()


def print_annotation_report(annotation: Dict) -> str:
    """Generate a text report of the annotation."""
    regions = annotation['regions']
    name = annotation['name']
    chain_type = annotation.get('chain_type', 'Unknown')
    
    lines = [
        "=" * 70,
        f"VHH SEQUENCE ANNOTATION REPORT",
        f"Name: {name}",
        f"Chain Type: {chain_type}",
        f"Numbering Scheme: IMGT",
        "=" * 70,
        "",
        "REGION BREAKDOWN:",
        "-" * 50,
    ]
    
    total = 0
    for region_name in ['FR1', 'CDR1', 'FR2', 'CDR2', 'FR3', 'CDR3', 'FR4']:
        seq = regions[region_name]
        start, end = IMGT_REGIONS[region_name]
        length = len(seq) if seq else 0
        total += length
        lines.append(f"{region_name:6} (IMGT {start:3}-{end:3}): {seq or 'N/A'} [{length} aa]")
    
    lines.extend([
        "-" * 50,
        f"Total annotated length: {total} aa",
        "",
        "CDR SEQUENCES:",
        "-" * 50,
    ])
    
    for cdr in ['CDR1', 'CDR2', 'CDR3']:
        seq = regions[cdr]
        if seq:
            lines.append(f"{cdr}: {seq} ({len(seq)} aa)")
    
    lines.extend([
        "",
        "=" * 70,
    ])
    
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(
        description='VHH/Nanobody Sequence Annotation Tool',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  %(prog)s --sequence "QVQLVESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYA"
  %(prog)s --fasta my_vhh.fasta --output annotated.png
  %(prog)s --sequence "..." --name "My_Nanobody" --output output/my_vhh.png
        """
    )
    
    parser.add_argument('--sequence', '-s', type=str,
                        help='VHH amino acid sequence')
    parser.add_argument('--fasta', '-f', type=str,
                        help='Path to FASTA file containing VHH sequence(s)')
    parser.add_argument('--name', '-n', type=str, default='VHH',
                        help='Name for the sequence (default: VHH)')
    parser.add_argument('--output', '-o', type=str,
                        help='Output path for visualization PNG')
    parser.add_argument('--no-show', action='store_true',
                        help='Do not display the plot (just save)')
    parser.add_argument('--report', '-r', type=str,
                        help='Save text report to file')
    
    args = parser.parse_args()
    
    # Check input
    if not args.sequence and not args.fasta:
        parser.print_help()
        print("\nError: Provide either --sequence or --fasta")
        sys.exit(1)
    
    sequences = []
    
    if args.fasta:
        sequences = read_fasta(args.fasta)
        if not sequences:
            print(f"Error: No sequences found in {args.fasta}")
            sys.exit(1)
    else:
        sequences = [(args.name, args.sequence)]
    
    # Process each sequence
    for i, (name, seq) in enumerate(sequences):
        try:
            annotation = annotate_vhh(seq, name=name)
            
            # Determine output path
            if args.output:
                if len(sequences) > 1:
                    base = Path(args.output)
                    output_path = base.parent / f"{base.stem}_{i+1}{base.suffix}"
                else:
                    output_path = args.output
            else:
                output_path = f"output/{name.replace(' ', '_')}_annotated.png"
            
            # Create visualization
            create_visualization(annotation, output_path=output_path, 
                               show=not args.no_show)
            
            # Print/save report
            report = print_annotation_report(annotation)
            print(report)
            
            if args.report:
                report_path = Path(args.report)
                if len(sequences) > 1:
                    report_path = report_path.parent / f"{report_path.stem}_{i+1}{report_path.suffix}"
                with open(report_path, 'w') as f:
                    f.write(report)
                print(f"Report saved to: {report_path}")
                
        except Exception as e:
            print(f"Error processing {name}: {e}")
            import traceback
            traceback.print_exc()
            continue


if __name__ == '__main__':
    main()
