#!/usr/bin/env python3
"""
VHH Variants Database
=====================
Stores and manages metrics for 100K+ VHH variants against targets.

Database Schema:
- variants: VHH sequence information
- targets: Target protein information  
- predictions: Boltz-2 prediction results
- metrics: All confidence metrics
- plddt_scores: Per-residue pLDDT values

Usage:
    from vhh_database import VHHDatabase
    
    db = VHHDatabase("vhh_predictions.db")
    db.add_prediction(variant_name, sequence, target_name, target_seq, boltz2_result)
    df = db.get_top_binders(n=100, sort_by='iptm')
"""

import json
import sqlite3
import csv
import re
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Optional, Tuple, Any

# Optional: pandas for DataFrame export
try:
    import pandas as pd
    HAS_PANDAS = True
except ImportError:
    HAS_PANDAS = False


class VHHDatabase:
    """SQLite database for storing VHH variant predictions and metrics."""
    
    def __init__(self, db_path: str = "vhh_predictions.db"):
        """Initialize database connection and create tables if needed."""
        self.db_path = Path(db_path)
        self.conn = sqlite3.connect(str(self.db_path))
        self.conn.row_factory = sqlite3.Row  # Enable dict-like access
        self._create_tables()
        print(f"Database initialized: {self.db_path}")
    
    def _create_tables(self):
        """Create database schema."""
        cursor = self.conn.cursor()
        
        # Variants table - stores VHH sequences
        cursor.execute('''
            CREATE TABLE IF NOT EXISTS variants (
                id INTEGER PRIMARY KEY AUTOINCREMENT,
                name TEXT UNIQUE NOT NULL,
                sequence TEXT NOT NULL,
                length INTEGER NOT NULL,
                parent_name TEXT,
                mutations TEXT,
                created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP
            )
        ''')
        
        # Targets table - stores target proteins
        cursor.execute('''
            CREATE TABLE IF NOT EXISTS targets (
                id INTEGER PRIMARY KEY AUTOINCREMENT,
                name TEXT UNIQUE NOT NULL,
                sequence TEXT NOT NULL,
                length INTEGER NOT NULL,
                source TEXT,
                created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP
            )
        ''')
        
        # Predictions table - stores prediction runs
        cursor.execute('''
            CREATE TABLE IF NOT EXISTS predictions (
                id INTEGER PRIMARY KEY AUTOINCREMENT,
                variant_id INTEGER NOT NULL,
                target_id INTEGER NOT NULL,
                prediction_time REAL,
                structure_path TEXT,
                created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP,
                FOREIGN KEY (variant_id) REFERENCES variants(id),
                FOREIGN KEY (target_id) REFERENCES targets(id),
                UNIQUE(variant_id, target_id)
            )
        ''')
        
        # Metrics table - stores all Boltz-2 metrics
        cursor.execute('''
            CREATE TABLE IF NOT EXISTS metrics (
                id INTEGER PRIMARY KEY AUTOINCREMENT,
                prediction_id INTEGER UNIQUE NOT NULL,
                
                -- Overall metrics
                confidence REAL,
                ptm REAL,
                iptm REAL,
                
                -- Chain-specific metrics
                chain_a_ptm REAL,
                chain_b_ptm REAL,
                
                -- pLDDT metrics
                complex_plddt REAL,
                interface_plddt REAL,
                chain_a_mean_plddt REAL,
                chain_b_mean_plddt REAL,
                
                -- Distance error metrics
                complex_pde REAL,
                interface_pde REAL,
                
                -- Interface metrics
                interface_residues_a INTEGER,
                interface_residues_b INTEGER,
                
                -- Pairwise metrics (JSON)
                pairwise_iptm TEXT,
                
                -- Raw response (for debugging)
                raw_metrics TEXT,
                
                FOREIGN KEY (prediction_id) REFERENCES predictions(id)
            )
        ''')
        
        # Per-residue pLDDT scores (optional, for detailed analysis)
        cursor.execute('''
            CREATE TABLE IF NOT EXISTS plddt_scores (
                id INTEGER PRIMARY KEY AUTOINCREMENT,
                prediction_id INTEGER NOT NULL,
                chain TEXT NOT NULL,
                residue_num INTEGER NOT NULL,
                residue_name TEXT NOT NULL,
                plddt REAL NOT NULL,
                FOREIGN KEY (prediction_id) REFERENCES predictions(id)
            )
        ''')
        
        # Create indexes for fast querying
        cursor.execute('CREATE INDEX IF NOT EXISTS idx_metrics_confidence ON metrics(confidence DESC)')
        cursor.execute('CREATE INDEX IF NOT EXISTS idx_metrics_iptm ON metrics(iptm DESC)')
        cursor.execute('CREATE INDEX IF NOT EXISTS idx_metrics_chain_b_ptm ON metrics(chain_b_ptm DESC)')
        cursor.execute('CREATE INDEX IF NOT EXISTS idx_variants_name ON variants(name)')
        cursor.execute('CREATE INDEX IF NOT EXISTS idx_predictions_variant ON predictions(variant_id)')
        
        self.conn.commit()
    
    def add_variant(self, name: str, sequence: str, parent_name: str = None, 
                    mutations: str = None) -> int:
        """Add a VHH variant to the database."""
        cursor = self.conn.cursor()
        try:
            cursor.execute('''
                INSERT INTO variants (name, sequence, length, parent_name, mutations)
                VALUES (?, ?, ?, ?, ?)
            ''', (name, sequence, len(sequence), parent_name, mutations))
            self.conn.commit()
            return cursor.lastrowid
        except sqlite3.IntegrityError:
            # Already exists, get ID
            cursor.execute('SELECT id FROM variants WHERE name = ?', (name,))
            return cursor.fetchone()[0]
    
    def add_target(self, name: str, sequence: str, source: str = None) -> int:
        """Add a target protein to the database."""
        cursor = self.conn.cursor()
        try:
            cursor.execute('''
                INSERT INTO targets (name, sequence, length, source)
                VALUES (?, ?, ?, ?)
            ''', (name, sequence, len(sequence), source))
            self.conn.commit()
            return cursor.lastrowid
        except sqlite3.IntegrityError:
            cursor.execute('SELECT id FROM targets WHERE name = ?', (name,))
            return cursor.fetchone()[0]
    
    def add_prediction(self, variant_name: str, variant_seq: str,
                       target_name: str, target_seq: str,
                       boltz2_result: Dict, structure_path: str = None,
                       prediction_time: float = None,
                       parent_name: str = None, mutations: str = None) -> int:
        """
        Add a complete prediction with all metrics to the database.
        
        Args:
            variant_name: Name of VHH variant
            variant_seq: VHH amino acid sequence
            target_name: Name of target protein
            target_seq: Target amino acid sequence
            boltz2_result: Full Boltz-2 API response dictionary
            structure_path: Path to saved structure file
            prediction_time: Time taken for prediction (seconds)
            parent_name: Name of parent variant (for mutations)
            mutations: Description of mutations from parent
        
        Returns:
            prediction_id: ID of the new prediction record
        """
        cursor = self.conn.cursor()
        
        # Add variant and target
        variant_id = self.add_variant(variant_name, variant_seq, parent_name, mutations)
        target_id = self.add_target(target_name, target_seq)
        
        # Check if prediction already exists
        cursor.execute('''
            SELECT id FROM predictions WHERE variant_id = ? AND target_id = ?
        ''', (variant_id, target_id))
        existing = cursor.fetchone()
        
        if existing:
            prediction_id = existing[0]
            # Update existing prediction
            cursor.execute('''
                UPDATE predictions SET prediction_time = ?, structure_path = ?, 
                       created_at = CURRENT_TIMESTAMP
                WHERE id = ?
            ''', (prediction_time, structure_path, prediction_id))
            # Delete old metrics
            cursor.execute('DELETE FROM metrics WHERE prediction_id = ?', (prediction_id,))
            cursor.execute('DELETE FROM plddt_scores WHERE prediction_id = ?', (prediction_id,))
        else:
            # Create new prediction
            cursor.execute('''
                INSERT INTO predictions (variant_id, target_id, prediction_time, structure_path)
                VALUES (?, ?, ?, ?)
            ''', (variant_id, target_id, prediction_time, structure_path))
            prediction_id = cursor.lastrowid
        
        # Extract metrics from Boltz-2 result
        metrics = self._extract_metrics(boltz2_result)
        metrics['raw_metrics'] = json.dumps({
            k: v for k, v in boltz2_result.items() 
            if k not in ['structures', 'structure']
        })
        
        # Insert metrics
        cursor.execute('''
            INSERT INTO metrics (
                prediction_id, confidence, ptm, iptm,
                chain_a_ptm, chain_b_ptm,
                complex_plddt, interface_plddt, chain_a_mean_plddt, chain_b_mean_plddt,
                complex_pde, interface_pde,
                interface_residues_a, interface_residues_b,
                pairwise_iptm, raw_metrics
            ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        ''', (
            prediction_id,
            metrics.get('confidence'),
            metrics.get('ptm'),
            metrics.get('iptm'),
            metrics.get('chain_a_ptm'),
            metrics.get('chain_b_ptm'),
            metrics.get('complex_plddt'),
            metrics.get('interface_plddt'),
            metrics.get('chain_a_mean_plddt'),
            metrics.get('chain_b_mean_plddt'),
            metrics.get('complex_pde'),
            metrics.get('interface_pde'),
            metrics.get('interface_residues_a'),
            metrics.get('interface_residues_b'),
            metrics.get('pairwise_iptm'),
            metrics.get('raw_metrics')
        ))
        
        self.conn.commit()
        return prediction_id
    
    def _extract_metrics(self, result: Dict) -> Dict:
        """Extract all metrics from Boltz-2 API response."""
        metrics = {}
        
        # Overall metrics
        metrics['confidence'] = self._get_first(result.get('confidence_scores'))
        metrics['ptm'] = self._get_first(result.get('ptm_scores'))
        metrics['iptm'] = self._get_first(result.get('iptm_scores'))
        
        # Chain-specific pTM
        chains_ptm = result.get('chains_ptm_scores', [])
        metrics['chain_a_ptm'] = chains_ptm[0] if len(chains_ptm) > 0 else None
        metrics['chain_b_ptm'] = chains_ptm[1] if len(chains_ptm) > 1 else None
        
        # pLDDT metrics
        metrics['complex_plddt'] = self._get_first(result.get('complex_plddt_scores'))
        metrics['interface_plddt'] = self._get_first(result.get('complex_iplddt_scores'))
        
        # Distance error
        metrics['complex_pde'] = self._get_first(result.get('complex_pde_scores'))
        metrics['interface_pde'] = self._get_first(result.get('complex_ipde_scores'))
        
        # Pairwise iPTM (as JSON)
        pairwise = result.get('pair_chains_iptm_scores')
        if pairwise:
            metrics['pairwise_iptm'] = json.dumps(pairwise)
        
        return metrics
    
    def _get_first(self, value):
        """Get first element if list, otherwise return value."""
        if isinstance(value, list) and len(value) > 0:
            return value[0]
        return value
    
    def get_all_predictions(self) -> List[Dict]:
        """Get all predictions with metrics."""
        cursor = self.conn.cursor()
        cursor.execute('''
            SELECT 
                v.name as variant_name,
                v.sequence as variant_sequence,
                v.length as variant_length,
                v.parent_name,
                v.mutations,
                t.name as target_name,
                t.sequence as target_sequence,
                p.prediction_time,
                p.structure_path,
                p.created_at,
                m.*
            FROM predictions p
            JOIN variants v ON p.variant_id = v.id
            JOIN targets t ON p.target_id = t.id
            LEFT JOIN metrics m ON p.id = m.prediction_id
            ORDER BY m.confidence DESC
        ''')
        return [dict(row) for row in cursor.fetchall()]
    
    def get_top_binders(self, n: int = 100, sort_by: str = 'iptm', 
                        min_vhh_ptm: float = None,
                        target_name: str = None) -> List[Dict]:
        """
        Get top N binders sorted by specified metric.
        
        Args:
            n: Number of results to return
            sort_by: Metric to sort by ('confidence', 'iptm', 'ptm', 'chain_b_ptm', etc.)
            min_vhh_ptm: Minimum VHH pTM filter
            target_name: Filter by specific target
        
        Returns:
            List of prediction records
        """
        cursor = self.conn.cursor()
        
        query = '''
            SELECT 
                v.name as variant_name,
                v.sequence as variant_sequence,
                v.parent_name,
                v.mutations,
                t.name as target_name,
                m.confidence,
                m.ptm,
                m.iptm,
                m.chain_a_ptm,
                m.chain_b_ptm,
                m.complex_plddt,
                m.interface_plddt,
                m.complex_pde,
                m.interface_pde,
                p.structure_path,
                p.created_at
            FROM predictions p
            JOIN variants v ON p.variant_id = v.id
            JOIN targets t ON p.target_id = t.id
            JOIN metrics m ON p.id = m.prediction_id
            WHERE 1=1
        '''
        params = []
        
        if min_vhh_ptm is not None:
            query += ' AND m.chain_b_ptm >= ?'
            params.append(min_vhh_ptm)
        
        if target_name is not None:
            query += ' AND t.name = ?'
            params.append(target_name)
        
        # Validate sort column
        valid_sorts = ['confidence', 'iptm', 'ptm', 'chain_a_ptm', 'chain_b_ptm',
                       'complex_plddt', 'interface_plddt', 'complex_pde', 'interface_pde']
        if sort_by not in valid_sorts:
            sort_by = 'iptm'
        
        # For PDE, lower is better
        sort_order = 'ASC' if 'pde' in sort_by else 'DESC'
        query += f' ORDER BY m.{sort_by} {sort_order} LIMIT ?'
        params.append(n)
        
        cursor.execute(query, params)
        return [dict(row) for row in cursor.fetchall()]
    
    def get_variant_metrics(self, variant_name: str) -> Dict:
        """Get all metrics for a specific variant."""
        cursor = self.conn.cursor()
        cursor.execute('''
            SELECT 
                v.name as variant_name,
                v.sequence,
                t.name as target_name,
                m.*
            FROM predictions p
            JOIN variants v ON p.variant_id = v.id
            JOIN targets t ON p.target_id = t.id
            JOIN metrics m ON p.id = m.prediction_id
            WHERE v.name = ?
        ''', (variant_name,))
        row = cursor.fetchone()
        return dict(row) if row else None
    
    def get_statistics(self) -> Dict:
        """Get database statistics."""
        cursor = self.conn.cursor()
        
        stats = {}
        
        cursor.execute('SELECT COUNT(*) FROM variants')
        stats['total_variants'] = cursor.fetchone()[0]
        
        cursor.execute('SELECT COUNT(*) FROM targets')
        stats['total_targets'] = cursor.fetchone()[0]
        
        cursor.execute('SELECT COUNT(*) FROM predictions')
        stats['total_predictions'] = cursor.fetchone()[0]
        
        cursor.execute('''
            SELECT 
                AVG(confidence) as avg_confidence,
                AVG(iptm) as avg_iptm,
                AVG(chain_b_ptm) as avg_vhh_ptm,
                MAX(iptm) as max_iptm,
                MIN(iptm) as min_iptm
            FROM metrics
        ''')
        row = cursor.fetchone()
        if row:
            stats['avg_confidence'] = row[0]
            stats['avg_iptm'] = row[1]
            stats['avg_vhh_ptm'] = row[2]
            stats['max_iptm'] = row[3]
            stats['min_iptm'] = row[4]
        
        return stats
    
    def export_to_csv(self, output_path: str = "vhh_predictions.csv"):
        """Export all predictions to CSV."""
        predictions = self.get_all_predictions()
        
        if not predictions:
            print("No predictions to export")
            return
        
        # Get column names (excluding raw_metrics for cleaner output)
        columns = [k for k in predictions[0].keys() if k != 'raw_metrics']
        
        with open(output_path, 'w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=columns, extrasaction='ignore')
            writer.writeheader()
            writer.writerows(predictions)
        
        print(f"✓ Exported {len(predictions)} predictions to {output_path}")
        return output_path
    
    def export_to_dataframe(self):
        """Export all predictions to pandas DataFrame."""
        if not HAS_PANDAS:
            raise ImportError("pandas is required for DataFrame export. Install with: pip install pandas")
        
        predictions = self.get_all_predictions()
        df = pd.DataFrame(predictions)
        
        # Drop raw_metrics column for cleaner output
        if 'raw_metrics' in df.columns:
            df = df.drop(columns=['raw_metrics'])
        
        return df
    
    def query(self, sql: str, params: tuple = ()) -> List[Dict]:
        """Run a custom SQL query."""
        cursor = self.conn.cursor()
        cursor.execute(sql, params)
        return [dict(row) for row in cursor.fetchall()]
    
    def close(self):
        """Close database connection."""
        self.conn.close()
    
    def __enter__(self):
        return self
    
    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()


# ============================================================
# Convenience functions for quick access
# ============================================================

def create_database(db_path: str = "vhh_predictions.db") -> VHHDatabase:
    """Create and return a new database instance."""
    return VHHDatabase(db_path)


def print_summary(db: VHHDatabase):
    """Print a summary of the database."""
    stats = db.get_statistics()
    
    print("\n" + "=" * 60)
    print("VHH DATABASE SUMMARY")
    print("=" * 60)
    print(f"  Total variants:    {stats.get('total_variants', 0):,}")
    print(f"  Total targets:     {stats.get('total_targets', 0):,}")
    print(f"  Total predictions: {stats.get('total_predictions', 0):,}")
    print("-" * 60)
    if stats.get('avg_iptm') is not None:
        print(f"  Avg Confidence:    {stats.get('avg_confidence', 0):.3f}")
        print(f"  Avg iPTM:          {stats.get('avg_iptm', 0):.3f}")
        print(f"  Avg VHH pTM:       {stats.get('avg_vhh_ptm', 0):.3f}")
        print(f"  Best iPTM:         {stats.get('max_iptm', 0):.3f}")
        print(f"  Worst iPTM:        {stats.get('min_iptm', 0):.3f}")
    print("=" * 60 + "\n")


# ============================================================
# Demo / Test
# ============================================================

if __name__ == '__main__':
    # Demo usage
    print("VHH Database Module")
    print("=" * 40)
    
    # Create database
    db = VHHDatabase("demo_predictions.db")
    
    # Example: Add a mock prediction
    mock_result = {
        'confidence_scores': [0.75],
        'ptm_scores': [0.65],
        'iptm_scores': [0.45],
        'chains_ptm_scores': [0.60, 0.95],
        'complex_plddt_scores': [0.80],
        'complex_iplddt_scores': [0.70],
        'complex_pde_scores': [1.5],
        'complex_ipde_scores': [8.0],
    }
    
    # Add prediction
    pred_id = db.add_prediction(
        variant_name="3E12_WT",
        variant_seq="EVQLVESGGGLVQPGGSLRLSCVVSGFTLEDYAIGWFRQAPGKGREWVSAIDSGGSTYYADSLKGRFTISRDNSKNTLYLQMNSLRAEDTAVYFCNAYRFRDYWGQGTLVTVSS",
        target_name="Fas_ECD",
        target_seq="QVTDINSKGLELRKTVTTVETQNLEGLHHDGQFCHKPCPPGERKARDCTVNGDEPDCVPCQEGKEYTDKAHFSSKCRRCRLCDEGHGLEVEINCTRTQNTKCRCKPNFFCNSTVCEHCDPCTKCEHGIIKECTLTSNTKCKEEGSRSN",
        boltz2_result=mock_result,
        prediction_time=3.5,
        structure_path="structures/3E12_Fas.cif"
    )
    
    print(f"Added prediction ID: {pred_id}")
    
    # Print summary
    print_summary(db)
    
    # Get top binders
    top = db.get_top_binders(n=5, sort_by='iptm')
    print("Top binders by iPTM:")
    for i, pred in enumerate(top, 1):
        print(f"  {i}. {pred['variant_name']}: iPTM={pred['iptm']:.3f}, VHH_pTM={pred['chain_b_ptm']:.3f}")
    
    # Export to CSV
    db.export_to_csv("demo_export.csv")
    
    db.close()
    print("\nDemo complete!")

