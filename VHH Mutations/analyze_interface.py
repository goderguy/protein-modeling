#!/usr/bin/env python3
"""
Interface Analysis: 3E12 VHH + Fas Receptor ECD
================================================
Analyzes the Boltz-2 predicted complex to identify interacting residues
at the binding interface between the VHH and receptor.
"""

import subprocess
import sys
from pathlib import Path
from collections import defaultdict

# Install dependencies if needed
def install_deps():
    for pkg in ['matplotlib', 'numpy']:
        try:
            __import__(pkg)
        except ImportError:
            subprocess.check_call([sys.executable, "-m", "pip", "install", pkg, "-q"])

install_deps()

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, ConnectionPatch
import numpy as np

# Paths
SCRIPT_DIR = Path(__file__).parent
STRUCTURES_DIR = SCRIPT_DIR / "structures"
CIF_FILE = STRUCTURES_DIR / "3E12_Fas_complex_v2.cif"

# Sequences for reference
FAS_ECD = "QVTDINSKGLELRKTVTTVETQNLEGLHHDGQFCHKPCPPGERKARDCTVNGDEPDCVPCQEGKEYTDKAHFSSKCRRCRLCDEGHGLEVEINCTRTQNTKCRCKPNFFCNSTVCEHCDPCTKCEHGIIKECTLTSNTKCKEEGSRSN"
VHH_3E12 = "EVQLVESGGGLVQPGGSLRLSCVVSGFTLEDYAIGWFRQAPGKGREWVSAIDSGGSTYYAD SLKGRFTISRDNSKNTLYLQMNSLRAEDTAVYFCNAYRFRDYWGQGTLVTVSS".replace(" ", "")

# VHH regions (from ANARCI)
VHH_REGIONS = {
    'FR1': (1, 25),
    'CDR1': (26, 33),
    'FR2': (34, 50),
    'CDR2': (51, 57),
    'FR3': (58, 95),
    'CDR3': (96, 103),
    'FR4': (104, 114),
}

# Fas CRD domains
FAS_CRDS = {
    'CRD1': (27, 66),
    'CRD2': (69, 107),
    'CRD3': (110, 147),
}

# Distance cutoff for interface (Angstroms)
INTERFACE_CUTOFF = 5.0


def parse_mmcif(cif_path: Path) -> dict:
    """Parse mmCIF file to extract atom coordinates."""
    atoms = {'A': [], 'B': []}
    
    # Boltz-2 mmCIF format:
    # ATOM atom_id C CA . res_name entity_id seq_num ? chain x y z ...
    # Example: ATOM 2 C CA . GLN 1 1 ? A -35.09 1.70 20.74 ...
    # Index:   0    1 2 3  4 5     6         7       8 9    10    11    12
    
    with open(cif_path) as f:
        for line in f:
            if line.startswith('ATOM'):
                parts = line.split()
                if len(parts) >= 13:
                    try:
                        atom_type = parts[3]      # CA, N, C, CB, etc.
                        residue = parts[5]        # GLN, VAL, etc.
                        entity_id = parts[6]      # 1 for Fas, 2 for VHH
                        res_num = int(parts[7])   # residue number within chain
                        chain = parts[9]          # A or B
                        x = float(parts[10])
                        y = float(parts[11])
                        z = float(parts[12])
                        
                        # Only use CA atoms for interface calculation
                        if atom_type == 'CA':
                            if entity_id == '1' or chain == 'A':
                                # Fas ECD (entity 1, chain A)
                                atoms['A'].append({
                                    'res_num': res_num,
                                    'res_name': residue,
                                    'x': x, 'y': y, 'z': z
                                })
                            elif entity_id == '2' or chain == 'B':
                                # VHH (entity 2, chain B)
                                atoms['B'].append({
                                    'res_num': res_num,
                                    'res_name': residue,
                                    'x': x, 'y': y, 'z': z
                                })
                    except (ValueError, IndexError):
                        continue
    
    return atoms


def calculate_distances(atoms_a: list, atoms_b: list) -> list:
    """Calculate pairwise distances between chains."""
    contacts = []
    
    for atom_a in atoms_a:
        for atom_b in atoms_b:
            dist = np.sqrt(
                (atom_a['x'] - atom_b['x'])**2 +
                (atom_a['y'] - atom_b['y'])**2 +
                (atom_a['z'] - atom_b['z'])**2
            )
            if dist <= INTERFACE_CUTOFF:
                contacts.append({
                    'fas_res': atom_a['res_num'],
                    'fas_aa': FAS_ECD[atom_a['res_num'] - 1] if atom_a['res_num'] <= len(FAS_ECD) else '?',
                    'vhh_res': atom_b['res_num'],
                    'vhh_aa': VHH_3E12[atom_b['res_num'] - 1] if atom_b['res_num'] <= len(VHH_3E12) else '?',
                    'distance': dist
                })
    
    return contacts


def get_vhh_region(res_num: int) -> str:
    """Get VHH region for a residue number."""
    for region, (start, end) in VHH_REGIONS.items():
        if start <= res_num <= end:
            return region
    return 'Unknown'


def get_fas_domain(res_num: int) -> str:
    """Get Fas CRD for a residue number (UniProt numbering, offset by 26)."""
    uniprot_pos = res_num + 26  # ECD starts at position 26
    for crd, (start, end) in FAS_CRDS.items():
        if start <= uniprot_pos <= end:
            return crd
    return 'Linker'


def create_interface_visualization(contacts: list, output_path: Path):
    """Create visualization of interface contacts."""
    
    if not contacts:
        print("No contacts found within cutoff distance!")
        return
    
    # Get unique interface residues
    fas_interface = {}
    vhh_interface = {}
    
    for c in contacts:
        fas_key = c['fas_res']
        vhh_key = c['vhh_res']
        
        if fas_key not in fas_interface or c['distance'] < fas_interface[fas_key]['min_dist']:
            fas_interface[fas_key] = {
                'aa': c['fas_aa'],
                'min_dist': c['distance'],
                'domain': get_fas_domain(fas_key)
            }
        
        if vhh_key not in vhh_interface or c['distance'] < vhh_interface[vhh_key]['min_dist']:
            vhh_interface[vhh_key] = {
                'aa': c['vhh_aa'],
                'min_dist': c['distance'],
                'region': get_vhh_region(vhh_key)
            }
    
    # Create figure
    fig = plt.figure(figsize=(20, 16), facecolor='#0a0a1a')
    
    # Title
    fig.text(0.5, 0.96, '3E12 VHH – Fas Receptor Interface Analysis', 
             fontsize=28, fontweight='bold', ha='center', color='white',
             fontfamily='monospace')
    fig.text(0.5, 0.92, f'Boltz-2 Predicted Complex | {len(contacts)} contacts within {INTERFACE_CUTOFF}Å', 
             fontsize=12, ha='center', color='#888888',
             fontfamily='monospace')
    
    # ===== Panel 1: Contact Map =====
    ax1 = fig.add_axes([0.08, 0.52, 0.4, 0.35])
    ax1.set_facecolor('#12122a')
    ax1.set_title('Contact Map', fontsize=14, fontweight='bold', color='white', pad=10)
    
    # Plot contacts
    fas_res = [c['fas_res'] for c in contacts]
    vhh_res = [c['vhh_res'] for c in contacts]
    distances = [c['distance'] for c in contacts]
    
    scatter = ax1.scatter(vhh_res, fas_res, c=distances, cmap='RdYlGn_r', 
                          s=80, alpha=0.8, edgecolors='white', linewidths=0.5)
    
    ax1.set_xlabel('3E12 VHH Residue', fontsize=11, color='white')
    ax1.set_ylabel('Fas ECD Residue', fontsize=11, color='white')
    ax1.tick_params(colors='white')
    ax1.set_xlim(0, 115)
    ax1.set_ylim(0, 150)
    
    # Add CDR regions as shaded areas
    cdr_colors = {'CDR1': '#e74c3c', 'CDR2': '#e74c3c', 'CDR3': '#e74c3c'}
    for region, (start, end) in VHH_REGIONS.items():
        if 'CDR' in region:
            ax1.axvspan(start, end, alpha=0.15, color=cdr_colors[region])
            ax1.text(start + (end-start)/2, 145, region, fontsize=8, ha='center', 
                    color=cdr_colors[region], fontweight='bold')
    
    # Colorbar
    cbar = plt.colorbar(scatter, ax=ax1, shrink=0.8)
    cbar.set_label('Distance (Å)', color='white', fontsize=10)
    cbar.ax.yaxis.set_tick_params(color='white')
    plt.setp(plt.getp(cbar.ax.axes, 'yticklabels'), color='white')
    
    # ===== Panel 2: Interface Residues List =====
    ax2 = fig.add_axes([0.55, 0.52, 0.4, 0.35])
    ax2.set_facecolor('#12122a')
    ax2.axis('off')
    ax2.set_title('Interface Residues', fontsize=14, fontweight='bold', color='white', pad=10)
    
    # VHH interface residues
    ax2.text(0.02, 0.95, '3E12 VHH Interface:', fontsize=12, fontweight='bold', 
            color='#f39c12', transform=ax2.transAxes)
    
    y = 0.88
    region_residues = defaultdict(list)
    for res, data in sorted(vhh_interface.items()):
        region_residues[data['region']].append(f"{data['aa']}{res}")
    
    for region in ['CDR1', 'CDR2', 'CDR3', 'FR1', 'FR2', 'FR3', 'FR4']:
        if region in region_residues:
            color = '#e74c3c' if 'CDR' in region else '#3498db'
            residues = ', '.join(region_residues[region])
            ax2.text(0.05, y, f"{region}: ", fontsize=10, color=color, 
                    fontweight='bold', transform=ax2.transAxes)
            ax2.text(0.18, y, residues, fontsize=10, color='white', 
                    transform=ax2.transAxes, fontfamily='monospace')
            y -= 0.08
    
    # Fas interface residues
    y -= 0.05
    ax2.text(0.02, y, 'Fas ECD Interface:', fontsize=12, fontweight='bold', 
            color='#2ecc71', transform=ax2.transAxes)
    y -= 0.08
    
    domain_residues = defaultdict(list)
    for res, data in sorted(fas_interface.items()):
        domain_residues[data['domain']].append(f"{data['aa']}{res+26}")  # UniProt numbering
    
    domain_colors = {'CRD1': '#e74c3c', 'CRD2': '#3498db', 'CRD3': '#2ecc71', 'Linker': '#95a5a6'}
    for domain in ['CRD1', 'CRD2', 'CRD3', 'Linker']:
        if domain in domain_residues:
            residues = ', '.join(domain_residues[domain])
            ax2.text(0.05, y, f"{domain}: ", fontsize=10, color=domain_colors[domain], 
                    fontweight='bold', transform=ax2.transAxes)
            ax2.text(0.18, y, residues, fontsize=10, color='white', 
                    transform=ax2.transAxes, fontfamily='monospace')
            y -= 0.08
    
    # ===== Panel 3: Interaction diagram =====
    ax3 = fig.add_axes([0.1, 0.08, 0.8, 0.38])
    ax3.set_facecolor('#12122a')
    ax3.set_xlim(0, 1)
    ax3.set_ylim(0, 1)
    ax3.axis('off')
    ax3.set_title('Binding Interface Schematic', fontsize=14, fontweight='bold', color='white', pad=15)
    
    # Draw VHH bar
    vhh_y = 0.75
    for region, (start, end) in VHH_REGIONS.items():
        x_start = 0.1 + (start - 1) / len(VHH_3E12) * 0.8
        width = (end - start + 1) / len(VHH_3E12) * 0.8
        color = '#e74c3c' if 'CDR' in region else '#3498db'
        
        # Check if this region has interface residues
        has_interface = any(start <= r <= end for r in vhh_interface.keys())
        alpha = 0.9 if has_interface else 0.4
        linewidth = 3 if has_interface else 1
        
        rect = mpatches.FancyBboxPatch(
            (x_start, vhh_y - 0.03), width, 0.06,
            boxstyle="round,pad=0.005",
            facecolor=color, alpha=alpha,
            edgecolor='white' if has_interface else color,
            linewidth=linewidth
        )
        ax3.add_patch(rect)
        
        if end - start > 5:
            ax3.text(x_start + width/2, vhh_y, region, fontsize=8, ha='center', 
                    va='center', color='white', fontweight='bold')
    
    ax3.text(0.05, vhh_y, '3E12', fontsize=12, ha='right', va='center', 
            color='#f39c12', fontweight='bold')
    
    # Draw Fas bar
    fas_y = 0.25
    fas_ecd_start = 26
    for domain, (start, end) in FAS_CRDS.items():
        x_start = 0.1 + (start - fas_ecd_start) / len(FAS_ECD) * 0.8
        width = (end - start + 1) / len(FAS_ECD) * 0.8
        color = domain_colors[domain]
        
        # Check if this domain has interface residues
        has_interface = any(start <= (r + fas_ecd_start) <= end for r in fas_interface.keys())
        alpha = 0.9 if has_interface else 0.4
        linewidth = 3 if has_interface else 1
        
        rect = mpatches.FancyBboxPatch(
            (x_start, fas_y - 0.03), width, 0.06,
            boxstyle="round,pad=0.005",
            facecolor=color, alpha=alpha,
            edgecolor='white' if has_interface else color,
            linewidth=linewidth
        )
        ax3.add_patch(rect)
        ax3.text(x_start + width/2, fas_y, domain, fontsize=8, ha='center', 
                va='center', color='white', fontweight='bold')
    
    ax3.text(0.05, fas_y, 'Fas', fontsize=12, ha='right', va='center', 
            color='#2ecc71', fontweight='bold')
    
    # Draw interaction lines
    for contact in contacts:
        vhh_x = 0.1 + (contact['vhh_res'] - 1) / len(VHH_3E12) * 0.8
        fas_x = 0.1 + (contact['fas_res'] - 1) / len(FAS_ECD) * 0.8
        
        # Color by distance
        if contact['distance'] < 3.5:
            line_color = '#e74c3c'  # Strong contact
            alpha = 0.6
        elif contact['distance'] < 4.5:
            line_color = '#f39c12'  # Medium
            alpha = 0.4
        else:
            line_color = '#3498db'  # Weak
            alpha = 0.2
        
        ax3.plot([vhh_x, fas_x], [vhh_y - 0.03, fas_y + 0.03], 
                color=line_color, alpha=alpha, linewidth=1)
    
    # Legend
    ax3.text(0.1, 0.1, 'Contact distance: ', fontsize=9, color='#888888')
    ax3.text(0.25, 0.1, '●', fontsize=12, color='#e74c3c')
    ax3.text(0.28, 0.1, '<3.5Å  ', fontsize=9, color='white')
    ax3.text(0.36, 0.1, '●', fontsize=12, color='#f39c12')
    ax3.text(0.39, 0.1, '3.5-4.5Å  ', fontsize=9, color='white')
    ax3.text(0.50, 0.1, '●', fontsize=12, color='#3498db')
    ax3.text(0.53, 0.1, '>4.5Å', fontsize=9, color='white')
    
    ax3.text(0.7, 0.1, '│ Highlighted regions: interface residues present', 
            fontsize=9, color='#888888')
    
    # Save
    plt.savefig(output_path, dpi=150, facecolor='#0a0a1a', edgecolor='none',
                bbox_inches='tight', pad_inches=0.3)
    plt.close()
    
    print(f"✓ Interface visualization saved: {output_path}")


def print_contact_summary(contacts: list):
    """Print summary of contacts."""
    if not contacts:
        print("No contacts found!")
        return
    
    print("\n" + "=" * 70)
    print("INTERFACE CONTACT ANALYSIS")
    print("=" * 70)
    print(f"Cutoff distance: {INTERFACE_CUTOFF} Å")
    print(f"Total contacts: {len(contacts)}")
    print("-" * 70)
    
    # Get unique residues
    fas_residues = set()
    vhh_residues = set()
    for c in contacts:
        fas_residues.add(c['fas_res'])
        vhh_residues.add(c['vhh_res'])
    
    print(f"\nFas ECD interface residues: {len(fas_residues)}")
    print(f"VHH interface residues: {len(vhh_residues)}")
    
    # Breakdown by region
    print("\n--- VHH Interface by Region ---")
    region_counts = defaultdict(list)
    for c in contacts:
        region = get_vhh_region(c['vhh_res'])
        region_counts[region].append(c)
    
    for region in ['FR1', 'CDR1', 'FR2', 'CDR2', 'FR3', 'CDR3', 'FR4']:
        if region in region_counts:
            residues = set(c['vhh_res'] for c in region_counts[region])
            print(f"  {region}: {len(residues)} residues")
    
    print("\n--- Fas Interface by Domain ---")
    domain_counts = defaultdict(list)
    for c in contacts:
        domain = get_fas_domain(c['fas_res'])
        domain_counts[domain].append(c)
    
    for domain in ['CRD1', 'CRD2', 'CRD3', 'Linker']:
        if domain in domain_counts:
            residues = set(c['fas_res'] for c in domain_counts[domain])
            print(f"  {domain}: {len(residues)} residues")
    
    # Top contacts
    print("\n--- Closest Contacts (top 10) ---")
    sorted_contacts = sorted(contacts, key=lambda x: x['distance'])[:10]
    print(f"{'VHH':<8} {'Fas':<8} {'Distance':<10} {'VHH Region':<10} {'Fas Domain'}")
    print("-" * 50)
    for c in sorted_contacts:
        vhh_str = f"{c['vhh_aa']}{c['vhh_res']}"
        fas_str = f"{c['fas_aa']}{c['fas_res']+26}"  # UniProt numbering
        region = get_vhh_region(c['vhh_res'])
        domain = get_fas_domain(c['fas_res'])
        print(f"{vhh_str:<8} {fas_str:<8} {c['distance']:.2f}Å     {region:<10} {domain}")
    
    print("=" * 70 + "\n")


def main():
    """Main function."""
    import argparse
    parser = argparse.ArgumentParser(description='Interface Analysis')
    parser.add_argument('--open', action='store_true', help='Open visualization')
    parser.add_argument('--cutoff', type=float, default=5.0, help='Distance cutoff (Å)')
    args = parser.parse_args()
    
    global INTERFACE_CUTOFF
    INTERFACE_CUTOFF = args.cutoff
    
    print("=" * 60)
    print("3E12 VHH – FAS ECD INTERFACE ANALYSIS")
    print("=" * 60)
    
    if not CIF_FILE.exists():
        print(f"Error: CIF file not found: {CIF_FILE}")
        print("Run predict_complex_v2.py first to generate the structure.")
        return
    
    print(f"Loading: {CIF_FILE}")
    
    # Parse structure
    atoms = parse_mmcif(CIF_FILE)
    print(f"Fas ECD atoms (CA): {len(atoms['A'])}")
    print(f"VHH atoms (CA): {len(atoms['B'])}")
    
    if not atoms['A'] or not atoms['B']:
        print("Warning: Could not parse both chains. Trying alternative parsing...")
        # Alternative parsing based on entity_id (adjusted indices)
        atoms = {'A': [], 'B': []}
        with open(CIF_FILE) as f:
            for line in f:
                if line.startswith('ATOM'):
                    parts = line.split()
                    if len(parts) >= 13 and parts[3] == 'CA':
                        try:
                            entity_id = parts[6]
                            res_num = int(parts[7])
                            x, y, z = float(parts[10]), float(parts[11]), float(parts[12])
                            
                            if entity_id == '1':
                                atoms['A'].append({'res_num': res_num, 'res_name': parts[5], 
                                                  'x': x, 'y': y, 'z': z})
                            elif entity_id == '2':
                                atoms['B'].append({'res_num': res_num, 'res_name': parts[5], 
                                                  'x': x, 'y': y, 'z': z})
                        except:
                            continue
        
        print(f"After re-parsing - Fas: {len(atoms['A'])}, VHH: {len(atoms['B'])}")
    
    # Calculate contacts
    print(f"\nCalculating contacts (cutoff: {INTERFACE_CUTOFF}Å)...")
    contacts = calculate_distances(atoms['A'], atoms['B'])
    
    # Print summary
    print_contact_summary(contacts)
    
    # Create visualization
    output_path = STRUCTURES_DIR / "interface_analysis.png"
    create_interface_visualization(contacts, output_path)
    
    if args.open:
        import subprocess
        subprocess.Popen(['open', str(output_path)])
    
    print(f"\nTo view: open {output_path}")


if __name__ == '__main__':
    main()

