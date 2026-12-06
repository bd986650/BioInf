"""Small, strict PDB readers for this 100-residue monomer assignment."""
import math
from pathlib import Path

AA = dict(zip(
    'ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR'.split(),
    'ACDEFGHIKLMNPQRSTVWY'))


def ca_records(path, chain='A'):
    records = []
    seen = set()
    for line in Path(path).read_text().splitlines():
        if line.startswith('ENDMDL'):
            break  # first model only
        if not line.startswith('ATOM  ') or line[12:16].strip() != 'CA' or line[21] != chain:
            continue
        if line[16] not in [' ', 'A']:
            continue
        key = (line[22:26].strip(), line[26])
        if key in seen:
            raise ValueError(f'Duplicate C-alpha: {key}')
        seen.add(key)
        xyz = tuple(float(line[start:start+8]) for start in [30, 38, 46])
        if not all(math.isfinite(x) for x in xyz):
            raise ValueError('Non-finite coordinate')
        records.append(dict(resid=key[0], aa=AA[line[17:20]], xyz=xyz,
                            bfactor=float(line[60:66])))
    if not records:
        raise ValueError(f'No C-alpha atoms in chain {chain}: {path}')
    return records


def expected_sequence(root):
    return ''.join(line.strip() for line in (Path(root)/'input/sequence.fasta').read_text().splitlines()
                   if line and not line.startswith('>'))


def validate_model(path, sequence):
    records = ca_records(path)
    observed = ''.join(r['aa'] for r in records)
    if observed != sequence:
        raise ValueError(f'Sequence mismatch for {path}: expected {len(sequence)} residues, got {len(observed)}')
    return records
