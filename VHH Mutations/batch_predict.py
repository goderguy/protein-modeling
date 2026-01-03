#!/usr/bin/env python3
"""
Batch VHH Variant Prediction
============================
Predict structures and binding metrics for thousands of VHH variants.

Usage:
    # From a FASTA file of variants
    python batch_predict.py --variants variants.fasta --target Fas_ECD
    
    # Generate single-point mutations
    python batch_predict.py --parent 3E12 --mutate-all-positions
    
    # Resume interrupted batch
    python batch_predict.py --variants variants.fasta --resume

Features:
    - Automatic checkpointing (resume after interruption)
    - Rate limiting to respect API limits
    - Progress tracking with ETA
    - All results stored in SQLite database
    - CSV export for analysis
"""

import argparse
import json
import os
import sys
import time
from pathlib import Path
from typing import Dict, List, Tuple, Generator
import urllib.request
import urllib.error

from vhh_database import VHHDatabase, print_summary

# Configuration
SCRIPT_DIR = Path(__file__).parent
CONFIG_FILE = SCRIPT_DIR / "config.txt"
DB_PATH = SCRIPT_DIR / "vhh_predictions.db"
STRUCTURES_DIR = SCRIPT_DIR / "structures"

# API Configuration
NVIDIA_API_URL = "https://health.api.nvidia.com/v1/biology/mit/boltz2/predict"
RATE_LIMIT_DELAY = 1.0  # Seconds between API calls

# Default sequences
DEFAULT_PARENT_VHH = "EVQLVESGGGLVQPGGSLRLSCVVSGFTLEDYAIGWFRQAPGKGREWVSAIDSGGSTYYADSLKGRFTISRDNSKNTLYLQMNSLRAEDTAVYFCNAYRFRDYWGQGTLVTVSS"
DEFAULT_TARGET = {
    "name": "Fas_ECD",
    "sequence": "QVTDINSKGLELRKTVTTVETQNLEGLHHDGQFCHKPCPPGERKARDCTVNGDEPDCVPCQEGKEYTDKAHFSSKCRRCRLCDEGHGLEVEINCTRTQNTKCRCKPNFFCNSTVCEHCDPCTKCEHGIIKECTLTSNTKCKEEGSRSN",
    "source": "UniProt P25445 (26-173)"
}

# Amino acids for mutations
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"


def load_api_key() -> str:
    """Load NVIDIA API key from config file or environment."""
    api_key = os.environ.get('NVIDIA_API_KEY')
    if not api_key and CONFIG_FILE.exists():
        for line in open(CONFIG_FILE):
            if line.startswith('NVIDIA_API_KEY='):
                api_key = line.split('=')[1].strip()
    return api_key


def read_fasta(fasta_path: str) -> List[Tuple[str, str]]:
    """Read sequences from FASTA file. Returns list of (name, sequence) tuples."""
    sequences = []
    current_name = None
    current_seq = []
    
    with open(fasta_path) as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if current_name:
                    sequences.append((current_name, ''.join(current_seq)))
                current_name = line[1:].split()[0]  # Take first word after >
                current_seq = []
            elif line:
                current_seq.append(line.replace(' ', ''))
        
        if current_name:
            sequences.append((current_name, ''.join(current_seq)))
    
    return sequences


def generate_single_mutations(parent_name: str, parent_seq: str) -> Generator[Tuple[str, str, str], None, None]:
    """
    Generate all single-point mutations of a sequence.
    Yields: (variant_name, sequence, mutation_description)
    """
    for pos, wt_aa in enumerate(parent_seq):
        for mut_aa in AMINO_ACIDS:
            if mut_aa != wt_aa:
                # Create mutant sequence
                mutant_seq = parent_seq[:pos] + mut_aa + parent_seq[pos+1:]
                # Name format: 3E12_A1G (parent_WTpositionMUT)
                mutation = f"{wt_aa}{pos+1}{mut_aa}"
                variant_name = f"{parent_name}_{mutation}"
                yield variant_name, mutant_seq, mutation


def generate_double_mutations(parent_name: str, parent_seq: str, 
                             max_combinations: int = 10000) -> Generator[Tuple[str, str, str], None, None]:
    """
    Generate double-point mutations (limited by max_combinations).
    """
    count = 0
    for pos1 in range(len(parent_seq)):
        for pos2 in range(pos1 + 1, len(parent_seq)):
            for mut1 in AMINO_ACIDS:
                if mut1 == parent_seq[pos1]:
                    continue
                for mut2 in AMINO_ACIDS:
                    if mut2 == parent_seq[pos2]:
                        continue
                    if count >= max_combinations:
                        return
                    
                    mutant_seq = (parent_seq[:pos1] + mut1 + 
                                  parent_seq[pos1+1:pos2] + mut2 + 
                                  parent_seq[pos2+1:])
                    mutation = f"{parent_seq[pos1]}{pos1+1}{mut1}+{parent_seq[pos2]}{pos2+1}{mut2}"
                    variant_name = f"{parent_name}_{mutation}"
                    yield variant_name, mutant_seq, mutation
                    count += 1


def run_single_prediction(api_key: str, variant_name: str, variant_seq: str,
                          target_name: str, target_seq: str,
                          save_structure: bool = False) -> Dict:
    """Run a single Boltz-2 prediction."""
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
    
    start_time = time.time()
    
    req = urllib.request.Request(
        NVIDIA_API_URL,
        data=json.dumps(payload).encode('utf-8'),
        headers=headers,
        method='POST'
    )
    
    with urllib.request.urlopen(req, timeout=900) as response:
        result = json.loads(response.read().decode('utf-8'))
    
    prediction_time = time.time() - start_time
    
    # Add metadata
    result['_prediction_time'] = prediction_time
    result['_variant_name'] = variant_name
    result['_variant_seq'] = variant_seq
    result['_target_name'] = target_name
    result['_target_seq'] = target_seq
    
    # Optionally save structure
    if save_structure and 'structures' in result and result['structures']:
        structure = result['structures'][0].get('structure', '')
        STRUCTURES_DIR.mkdir(exist_ok=True)
        cif_path = STRUCTURES_DIR / f"{variant_name}_{target_name}.cif"
        with open(cif_path, 'w') as f:
            f.write(structure)
        result['_structure_path'] = str(cif_path)
    
    return result


def get_completed_variants(db: VHHDatabase) -> set:
    """Get set of variant names that have already been predicted."""
    cursor = db.conn.cursor()
    cursor.execute('SELECT name FROM variants')
    return {row[0] for row in cursor.fetchall()}


def format_time(seconds: float) -> str:
    """Format seconds into human-readable time."""
    if seconds < 60:
        return f"{seconds:.0f}s"
    elif seconds < 3600:
        return f"{seconds/60:.1f}m"
    else:
        return f"{seconds/3600:.1f}h"


def run_batch_predictions(variants: List[Tuple[str, str]], 
                          target_name: str, target_seq: str,
                          api_key: str, db: VHHDatabase,
                          parent_name: str = None,
                          save_structures: bool = False,
                          resume: bool = True):
    """
    Run predictions for a batch of variants.
    
    Args:
        variants: List of (name, sequence) tuples
        target_name: Name of target protein
        target_seq: Target amino acid sequence
        api_key: NVIDIA API key
        db: Database instance
        parent_name: Name of parent variant (for mutations)
        save_structures: Whether to save structure files
        resume: Whether to skip already-completed variants
    """
    total = len(variants)
    
    # Get completed variants for resume
    completed = get_completed_variants(db) if resume else set()
    to_run = [(n, s) for n, s in variants if n not in completed]
    skipped = total - len(to_run)
    
    if skipped > 0:
        print(f"Resuming: skipping {skipped} already-completed variants")
    
    print(f"\nStarting batch prediction: {len(to_run)} variants")
    print("=" * 60)
    
    successful = 0
    failed = 0
    start_time = time.time()
    
    for i, (variant_name, variant_seq) in enumerate(to_run):
        try:
            # Run prediction
            result = run_single_prediction(
                api_key, variant_name, variant_seq,
                target_name, target_seq,
                save_structure=save_structures
            )
            
            # Determine mutation description
            mutations = None
            if parent_name:
                mutations = variant_name.replace(f"{parent_name}_", "")
            
            # Store in database
            db.add_prediction(
                variant_name=variant_name,
                variant_seq=variant_seq,
                target_name=target_name,
                target_seq=target_seq,
                boltz2_result=result,
                structure_path=result.get('_structure_path'),
                prediction_time=result.get('_prediction_time'),
                parent_name=parent_name,
                mutations=mutations
            )
            
            successful += 1
            
            # Progress update
            elapsed = time.time() - start_time
            rate = successful / elapsed if elapsed > 0 else 0
            remaining = (len(to_run) - i - 1) / rate if rate > 0 else 0
            
            # Extract key metrics for display
            confidence = result.get('confidence_scores', [0])[0]
            iptm = result.get('iptm_scores', [0])[0]
            
            print(f"[{i+1}/{len(to_run)}] {variant_name}: conf={confidence:.3f} iPTM={iptm:.3f} "
                  f"({format_time(elapsed)} elapsed, ETA: {format_time(remaining)})")
            
        except urllib.error.HTTPError as e:
            failed += 1
            print(f"[{i+1}/{len(to_run)}] {variant_name}: FAILED - HTTP {e.code}")
            
        except Exception as e:
            failed += 1
            print(f"[{i+1}/{len(to_run)}] {variant_name}: FAILED - {str(e)[:50]}")
        
        # Rate limiting
        time.sleep(RATE_LIMIT_DELAY)
    
    # Summary
    total_time = time.time() - start_time
    print("\n" + "=" * 60)
    print("BATCH PREDICTION COMPLETE")
    print("=" * 60)
    print(f"  Successful: {successful}")
    print(f"  Failed:     {failed}")
    print(f"  Skipped:    {skipped}")
    print(f"  Total time: {format_time(total_time)}")
    if successful > 0:
        print(f"  Avg time:   {total_time/successful:.1f}s per variant")
    print("=" * 60)


def main():
    parser = argparse.ArgumentParser(
        description='Batch VHH Variant Prediction with Boltz-2',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Predict variants from FASTA file
  python batch_predict.py --variants my_variants.fasta
  
  # Generate and predict all single mutations
  python batch_predict.py --mutate-single --parent-name 3E12
  
  # Limit to first 100 mutations
  python batch_predict.py --mutate-single --limit 100
  
  # Resume interrupted batch
  python batch_predict.py --variants variants.fasta --resume
  
  # Save structure files (uses more disk space)
  python batch_predict.py --variants variants.fasta --save-structures
        """
    )
    
    # Input options
    input_group = parser.add_mutually_exclusive_group(required=True)
    input_group.add_argument('--variants', type=str,
                            help='FASTA file with variant sequences')
    input_group.add_argument('--mutate-single', action='store_true',
                            help='Generate all single-point mutations')
    input_group.add_argument('--mutate-double', action='store_true',
                            help='Generate double-point mutations')
    
    # Parent sequence options
    parser.add_argument('--parent-name', type=str, default='3E12',
                       help='Name of parent VHH (default: 3E12)')
    parser.add_argument('--parent-seq', type=str,
                       help='Parent VHH sequence (default: 3E12 sequence)')
    
    # Target options
    parser.add_argument('--target-name', type=str, default='Fas_ECD',
                       help='Name of target protein (default: Fas_ECD)')
    parser.add_argument('--target-seq', type=str,
                       help='Target protein sequence')
    
    # Batch options
    parser.add_argument('--limit', type=int,
                       help='Limit number of predictions')
    parser.add_argument('--resume', action='store_true', default=True,
                       help='Resume from checkpoint (skip completed variants)')
    parser.add_argument('--no-resume', action='store_true',
                       help='Do not resume (re-run all variants)')
    parser.add_argument('--save-structures', action='store_true',
                       help='Save structure files (uses more disk space)')
    
    # Output options
    parser.add_argument('--db', type=str, default=str(DB_PATH),
                       help='Database file path')
    parser.add_argument('--export-csv', type=str,
                       help='Export results to CSV after completion')
    
    args = parser.parse_args()
    
    # Load API key
    api_key = load_api_key()
    if not api_key:
        print("ERROR: NVIDIA API key not found")
        print("Set NVIDIA_API_KEY environment variable or add to config.txt")
        sys.exit(1)
    
    # Get parent sequence
    parent_seq = args.parent_seq or DEFAULT_PARENT_VHH
    parent_name = args.parent_name
    
    # Get target sequence
    target_name = args.target_name
    target_seq = args.target_seq or DEFAULT_TARGET['sequence']
    
    # Generate or load variants
    variants = []
    
    if args.variants:
        # Load from FASTA
        print(f"Loading variants from: {args.variants}")
        variants = read_fasta(args.variants)
        parent_name = None  # Not from mutations
        
    elif args.mutate_single:
        # Generate single mutations
        print(f"Generating single-point mutations of {parent_name}...")
        for name, seq, mutation in generate_single_mutations(parent_name, parent_seq):
            variants.append((name, seq))
        print(f"Generated {len(variants)} single mutations")
        
    elif args.mutate_double:
        # Generate double mutations
        limit = args.limit or 10000
        print(f"Generating double mutations (limit: {limit})...")
        for name, seq, mutation in generate_double_mutations(parent_name, parent_seq, limit):
            variants.append((name, seq))
        print(f"Generated {len(variants)} double mutations")
    
    # Apply limit
    if args.limit and len(variants) > args.limit:
        print(f"Limiting to first {args.limit} variants")
        variants = variants[:args.limit]
    
    # Initialize database
    db = VHHDatabase(args.db)
    
    # Add target to database
    db.add_target(target_name, target_seq, source=DEFAULT_TARGET.get('source'))
    
    # Run batch predictions
    resume = not args.no_resume
    run_batch_predictions(
        variants=variants,
        target_name=target_name,
        target_seq=target_seq,
        api_key=api_key,
        db=db,
        parent_name=parent_name,
        save_structures=args.save_structures,
        resume=resume
    )
    
    # Print summary
    print_summary(db)
    
    # Export to CSV if requested
    csv_path = args.export_csv or str(SCRIPT_DIR / "vhh_predictions.csv")
    db.export_to_csv(csv_path)
    
    # Show top binders
    print("\nTop 10 Binders by iPTM:")
    print("-" * 60)
    top = db.get_top_binders(n=10, sort_by='iptm')
    for i, pred in enumerate(top, 1):
        print(f"  {i}. {pred['variant_name']}: iPTM={pred['iptm']:.3f}, "
              f"conf={pred['confidence']:.3f}, VHH_pTM={pred['chain_b_ptm']:.3f}")
    
    db.close()


if __name__ == '__main__':
    main()

