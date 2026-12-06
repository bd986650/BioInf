#!/usr/bin/env python3
"""Fallback LOCAL MMLigner run + PyMOL visualization; never called a web run.

The assignment requests MMLigner Web. Its linked form returned HTTP 404;
this script preserves the local program's complete output as an alternative.
It requires TWO actual model PDBs with the original 100-residue sequence.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
from datetime import datetime, timezone
from pdb_utils import ca_records, expected_sequence, validate_model

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--esmfold', type=Path, required=True)
    parser.add_argument('--rosettafold2', type=Path, required=True)
    parser.add_argument('--mmligner', type=Path, required=True)
    parser.add_argument('--pymol-modules', type=Path,
                        help='Optional directory containing the installed pymol/pymol2 modules')
    args = parser.parse_args()
    sequence = expected_sequence(ROOT)
    for path in [args.esmfold, args.rosettafold2]:
        validate_model(path, sequence)
    models = ROOT/'models'
    align = ROOT/'alignment'
    visual = ROOT/'visualization'
    for d in [models, align, visual]:
        d.mkdir(exist_ok=True)
    for src, name in [(args.esmfold, 'ESMFold.pdb'), (args.rosettafold2, 'RoseTTAFold2.pdb')]:
        dst = models/name
        if src.resolve() != dst.resolve():
            shutil.copy2(src, dst)
    command = [str(args.mmligner.resolve()), str(models/'ESMFold.pdb')+':A',
               str(models/'RoseTTAFold2.pdb')+':A', '-o', 'esmfold_vs_rosettafold2', '--superpose']
    started = datetime.now(timezone.utc).isoformat()
    with (align/'stdout.log').open('w') as stdout, (align/'stderr.log').open('w') as stderr:
        result = subprocess.run(command, cwd=align, stdout=stdout, stderr=stderr)
    provenance = dict(interface='local CLI fallback, NOT MMLigner Web', command=command,
                      started_at_utc=started, returncode=result.returncode, chain='A', assembly=1,
                      models_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                                     for p in [models/'ESMFold.pdb', models/'RoseTTAFold2.pdb']})
    (align/'run.json').write_text(json.dumps(provenance, indent=2)+'\n')
    result.check_returncode()
    stats = align/'esmfold_vs_rosettafold2__1.stats'
    fasta = align/'esmfold_vs_rosettafold2__1.afasta'
    transformed = align/'rosettafold2_superposed__1.pdb'
    for path in [stats, fasta, transformed]:
        if not path.is_file():
            raise RuntimeError(f'MMLigner did not produce the expected result: {path.name}')
    # MMLigner ranks alignments by compression; use rank 1 and retain all others.
    validate_model(transformed, sequence)
    seqs = []
    for line in fasta.read_text().splitlines():
        if line.startswith('>'):
            seqs.append('')
        elif line.strip():
            seqs[-1] += line.strip()
    if len(seqs) != 2 or any(s.replace('-', '').upper() != sequence for s in seqs):
        raise ValueError('Unexpected sequences in MMLigner alignment')
    if len(seqs[0]) != len(seqs[1]):
        raise ValueError('Unequal alignment lengths')
    esm = ca_records(models/'ESMFold.pdb')
    rf = ca_records(transformed)
    pairs = []
    i = j = 0
    for a, b in zip(*seqs):
        if a != '-' and b != '-':
            distance = sum((x-y)**2 for x, y in zip(esm[i]['xyz'], rf[j]['xyz']))**0.5
            pairs.append(dict(esmfold_residue=i+1, rosettafold2_residue=j+1, ca_distance_A=distance))
        i += a != '-'
        j += b != '-'
    if len(pairs) < 3:
        raise RuntimeError('No significant alignment with at least three residue pairs')
    rmsd = (sum(r['ca_distance_A']**2 for r in pairs)/len(pairs))**0.5
    reported = float(re.search(r'RMSD\s*=\s*([\d.eE+-]+)', stats.read_text()).group(1))
    if abs(rmsd-reported) > 0.02:
        raise ValueError(f'Independent RMSD {rmsd} disagrees with MMLigner {reported}')
    with (align/'residue_pairs.csv').open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(pairs[0]), lineterminator='\n')
        w.writeheader(); w.writerows(pairs)
    summary = dict(aligned_pairs=len(pairs),coverage_esmfold=len(pairs)/len(esm),
                   coverage_rosettafold2=len(pairs)/len(rf),ca_rmsd_A=rmsd,
                   mmligner_reported_rmsd_A=reported,selected_alignment_rank=1,
                   selection_rule='MMLigner maximum compression; other alignments retained')
    (align/'summary.json').write_text(json.dumps(summary, indent=2)+'\n')
    # Keep MMLigner's coordinates: never silently replace its fit with PyMOL align.
    combined = ['REMARK 900 COMPARISON ONLY: ESMFOLD CHAIN A, ROSETTAFOLD2 CHAIN B']
    serial = 1
    for src, chain in [(models/'ESMFold.pdb', 'A'), (transformed, 'B')]:
        for line in src.read_text().splitlines():
            if line.startswith(('ATOM  ', 'HETATM')):
                combined.append(line[:6]+f'{serial:5d}'+line[11:21]+chain+line[22:])
                serial += 1
        combined.append('TER')
    combined.append('END')
    overlay = visual/'overlay.pdb'
    overlay.write_text('\n'.join(combined)+'\n')
    if args.pymol_modules:
        import sys
        sys.path.insert(0,str(args.pymol_modules.resolve()))
    import pymol2
    with pymol2.PyMOL() as pm:
        c = pm.cmd
        c.load(str(overlay),'comparison')
        c.hide('everything','all')
        c.show('cartoon','all')
        c.color('cyan','chain A')
        c.color('magenta','chain B')
        c.bg_color('white')
        c.set('ray_opaque_background',1)
        c.set('antialias',2)
        c.orient('all')
        c.zoom('all',buffer=4)
        c.save(str(visual/'comparison.pse'))
        c.png(str(visual/'overlay.png'),width=1800,height=1400,dpi=180,ray=1)
        c.turn('y',90)
        c.png(str(visual/'overlay_rotated.png'),width=1800,height=1400,dpi=180,ray=1)
        # Reopen the session to verify its two chains and full residue counts.
        c.reinitialize()
        c.load(str(visual/'comparison.pse'))
        assert c.count_atoms('chain A and name CA') == len(sequence)
        assert c.count_atoms('chain B and name CA') == len(sequence)
    print(json.dumps(summary,indent=2))


if __name__ == '__main__':
    main()
