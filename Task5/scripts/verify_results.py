#!/usr/bin/env python3
"""Check exported predictions, actual notebook outputs, alignment and session."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import sys
import numpy as np
from PIL import Image, ImageStat
import nbformat
from pdb_utils import expected_sequence, validate_model, ca_records

ROOT = Path(__file__).resolve().parents[1]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pymol-modules', type=Path)
    args = parser.parse_args()
    if args.pymol_modules:
        sys.path.insert(0, str(args.pymol_modules.resolve()))
    seq = expected_sequence(ROOT)
    assert len(seq) == 100
    models = ROOT/'models'
    esm, rf = [validate_model(models/n, seq) for n in ['ESMFold.pdb', 'RoseTTAFold2.pdb']]
    esmmeta = json.loads((ROOT/'colab_outputs/Belov_Task5_ESMFold_API/run.json').read_text())
    rfprov = ROOT/'colab_outputs/RoseTTAFold2/provenance'
    rfmeta = json.loads((rfprov/'Belov_Task5_RF2_details.json').read_text())
    assert sha(models/'ESMFold.pdb') == esmmeta['sha256']
    assert sha(models/'RoseTTAFold2.pdb') == rfmeta['PDB_sha256']
    assert esmmeta['sequence'] == seq and esmmeta['http_status'] == 200
    rfrun = json.loads((rfprov/'Belov_Task5_RF2_run.json').read_text())
    assert rfrun['sequence'] == seq and rfrun['returncode'] == 0
    # Inspect recorded executed outputs, never source code masquerading as output.
    outputs = {}
    for model in ['ESMFold', 'RoseTTAFold2']:
        nb = nbformat.read(ROOT/f'notebooks/{model}_Belov.ipynb', as_version=4)
        nbformat.validate(nb)
        outputs[model] = '\n'.join(''.join(o.get('text', []))
            for c in nb.cells if c.cell_type == 'code' and c.execution_count
            for o in c.get('outputs', []) if o.output_type == 'stream')
    assert esmmeta['sha256'] in outputs['ESMFold']
    assert '"http_status": 200' in outputs['ESMFold']
    assert 'RF2_COMPLETED_JOB' in outputs['RoseTTAFold2']
    assert '"returncode": 0' in outputs['RoseTTAFold2']
    patch = json.loads((rfprov/'RoseTTAFold2_cpu_precision_patch.json').read_text())
    original = rfprov/'RoseTTAFold2_predict_original.py'
    patched = rfprov/'predict.py'
    assert sha(original) == patch['original_sha256']
    assert sha(patched) == patch['patched_sha256']
    assert original.read_text().replace('.half()', '.float()').replace(
        'torch.cuda.amp.autocast(True)', 'torch.cuda.amp.autocast(False)') == patched.read_text()
    aln = ROOT/'alignment'
    transformed = validate_model(aln/'rosettafold2_superposed__1.pdb', seq)
    x = np.array([r['xyz'] for r in rf]); t = np.array([r['xyz'] for r in transformed])
    dist = lambda xyz: np.linalg.norm(xyz[:, None]-xyz[None, :], axis=2)
    assert np.max(np.abs(dist(x)-dist(t))) < .004  # rigid transform + PDB rounding
    rows = list(csv.DictReader((aln/'residue_pairs.csv').open()))
    assert len(rows) == 50
    assert [int(r['esmfold_residue']) for r in rows] == list(range(47,66))+list(range(70,101))
    assert all(r['esmfold_residue'] == r['rosettafold2_residue'] for r in rows)
    deviations = [sum((a-b)**2 for a,b in zip(esm[int(r['esmfold_residue'])-1]['xyz'],
                                            transformed[int(r['rosettafold2_residue'])-1]['xyz'])) for r in rows]
    rmsd = float(np.sqrt(np.mean(deviations)))
    stats = (aln/'esmfold_vs_rosettafold2__1.stats').read_text()
    reported = float(re.search(r'RMSD\s*=\s*(\S+)', stats).group(1))
    assert abs(rmsd-reported) < .001
    assert int(re.search(r'Coverage\s*=\s*(\d+)', stats).group(1)) == len(rows)
    confidence = list(csv.DictReader((aln/'confidence_comparison.csv').open()))
    assert len(confidence) == 100
    for a,b,r in zip(esm,rf,confidence):
        assert abs(float(r['ESMFold_pLDDT_0_100'])-100*a['bfactor']) < 1e-8
        assert abs(float(r['RoseTTAFold2_pLDDT_0_100'])-b['bfactor']) < 1e-8
    overlay = ROOT/'visualization/overlay.pdb'
    assert np.allclose([r['xyz'] for r in ca_records(overlay, 'A')], [r['xyz'] for r in esm])
    assert np.allclose([r['xyz'] for r in ca_records(overlay, 'B')], t)
    import pymol2
    with pymol2.PyMOL() as pm:
        c = pm.cmd
        c.load(str(ROOT/'visualization/comparison.pse'))
        for chain, expected in [('A', esm), ('B', transformed)]:
            selection = f'chain {chain} and name CA'
            assert c.count_atoms(selection) == 100
            assert np.allclose(c.get_coords(selection), [r['xyz'] for r in expected], atol=.0001)
        chain_colors = {}
        for chain in ['A', 'B']:
            observed = []
            c.iterate(f'chain {chain} and name CA', 'observed.append(color)', space={'observed': observed})
            assert len(set(observed)) == 1
            chain_colors[chain] = observed[0]
        assert chain_colors['A'] != chain_colors['B']
    for name in ['overlay.png', 'overlay_rotated.png']:
        im = Image.open(ROOT/'visualization'/name).convert('RGB')
        assert im.size == (1800, 1400)
        assert min(ImageStat.Stat(im).stddev) > 10
    manifest_count = None
    if (ROOT/'SHA256SUMS').exists():
        manifest_count = 0
        for line in (ROOT/'SHA256SUMS').read_text().splitlines():
            digest, name = line.split('  ', 1)
            assert sha(ROOT/name) == digest, f'Checksum mismatch: {name}'
            manifest_count += 1
    print(json.dumps(dict(status='PASS', sequence_length=100, original_chain='A',
                          actual_executed_notebooks=2, verified_model_hashes=True,
                          cpu_patch_verified=True, rigid_transform_verified=True,
                          aligned_pairs=50, independent_ca_rmsd_A=rmsd,
                          session_reopened=True, image_dimensions=[1800,1400],
                          manifest_files_checked=manifest_count), indent=2))


if __name__ == '__main__':
    main()
