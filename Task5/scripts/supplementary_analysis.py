#!/usr/bin/env python3
"""Confidence profiles and a separate all-residue Kabsch fit (not MMLigner)."""
import csv
import json
from pathlib import Path
import numpy as np
from pdb_utils import expected_sequence, validate_model

ROOT = Path(__file__).resolve().parents[1]


def main():
    seq = expected_sequence(ROOT)
    esm, rf = [validate_model(ROOT/'models'/name, seq)
               for name in ['ESMFold.pdb', 'RoseTTAFold2.pdb']]
    # This API response uses fractional confidence. Keep both PDBs untouched.
    a = np.array([r['bfactor'] for r in esm]) * 100
    b = np.array([r['bfactor'] for r in rf])
    assert 0 < max(r['bfactor'] for r in esm) <= 1
    assert 1 < b.max() <= 100
    out = ROOT/'alignment'
    with (out/'confidence_comparison.csv').open('w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(['residue', 'amino_acid', 'ESMFold_pLDDT_0_100', 'RoseTTAFold2_pLDDT_0_100'])
        w.writerows((i+1, aa, float(a[i]), float(b[i])) for i, aa in enumerate(seq))
    summary = dict(esmfold_mean_ca_plddt_0_100=float(a.mean()),
                   rosettafold2_mean_ca_plddt_0_100=float(b.mean()),
                   raw_esmfold_bfactor_scale='0..1; multiplied by 100 for this comparison only; original PDB unchanged',
                   raw_rosettafold2_bfactor_scale='0..100 from RF2 writepdb')
    # 47..100 is a span; MMLigner excludes residues 66..69 within this span.
    for label, lo, hi in [('N_terminal_1_46', 1, 46),
                           ('span_47_100_not_all_aligned', 47, 100),
                           ('C_terminal_80_100', 80, 100)]:
        summary[label] = dict(ESMFold=float(a[lo-1:hi].mean()),
                              RoseTTAFold2=float(b[lo-1:hi].mean()))
    (out/'confidence_summary.json').write_text(json.dumps(summary, indent=2)+'\n')
    x = np.array([r['xyz'] for r in rf]); y = np.array([r['xyz'] for r in esm])
    xc = x-x.mean(axis=0); yc = y-y.mean(axis=0)
    u, _, vt = np.linalg.svd(xc.T@yc)
    correction = np.diag([1, 1, np.linalg.det(u@vt)])
    fitted = xc@(u@correction@vt)+y.mean(axis=0)
    rmsd = float(np.sqrt(np.mean(np.sum((fitted-y)**2, axis=1))))
    pairs = list(csv.DictReader((out/'residue_pairs.csv').open()))
    same = sum(p['esmfold_residue'] == p['rosettafold2_residue'] for p in pairs)
    metrics = dict(all_100_residue_identity_fit_rmsd_A=rmsd,
                   method='Independent Kabsch least-squares fit over positions 1..100; no outlier rejection; supplementary to MMLigner',
                   mmligner_same_index_pairs=same)
    (out/'supplementary_metrics.json').write_text(json.dumps(metrics, indent=2)+'\n')
    print(json.dumps({**metrics, **summary}, indent=2))


if __name__ == '__main__':
    main()
