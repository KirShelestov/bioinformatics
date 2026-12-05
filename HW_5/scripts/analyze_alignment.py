"""Apply the RCSB transformations, validate the fit and plot model confidence."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'alignment'
AA = dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(),
              'ARNDCQEGHILKMFPSTWYV'))

def atoms(path):
    return [s for s in path.read_text().splitlines() if s.startswith('ATOM  ') and s[21] == 'A']

def ca_data(lines):
    ca = [s for s in lines if s[12:16].strip() == 'CA']
    seq = ''.join(AA[s[17:20]] for s in ca)
    xyz = np.array([[float(s[30:38]), float(s[38:46]), float(s[46:54])] for s in ca])
    confidence = np.array([float(s[60:66]) for s in ca])
    return ca, seq, xyz, confidence

response = json.loads((OUT / 'rcsb_jce_response.json').read_text())
assert response['info']['status'] == 'COMPLETE'
assert response['meta']['alignment_method'] == 'ce'
result = response['results'][0]
block = result['structure_alignment'][0]
paths = [ROOT / 'predictions/RoseTTAFold2.pdb', ROOT / 'predictions/AlphaFold2.pdb']
lines = [atoms(p) for p in paths]
data = [ca_data(s) for s in lines]
target = ''.join((ROOT / 'data/sequence.fasta').read_text().splitlines()[1:])
for ca, seq, xyz, confidence in data:
    assert seq == target, 'Model sequence does not match the input'
    assert len(ca) == 100
    assert [int(s[22:26]) for s in ca] == list(range(1, 101))
    assert np.isfinite(xyz).all()
transforms = [np.array(t).reshape(4, 4, order='F') for t in block['transformations']]
transformed = [d[2] @ t[:3, :3].T + t[:3, 3] for d, t in zip(data, transforms)]
for t in transforms:
    assert np.allclose(t[:3, :3].T @ t[:3, :3], np.eye(3), atol=1e-6)
    assert np.isclose(np.linalg.det(t[:3, :3]), 1, atol=1e-6)
position_maps = []
for alignment in result['sequence_alignment']:
    mapping = {}
    for region in alignment['regions']:
        for j in range(region['length']):
            mapping[region['beg_index'] + j] = region['beg_seq_id'] + j
    position_maps.append(mapping)
columns = sorted(set(position_maps[0]) & set(position_maps[1]))
pairs = [(position_maps[0][c], position_maps[1][c]) for c in columns]
assert len(pairs) == result['summary']['n_aln_residue_pairs']
distances = np.array([np.linalg.norm(transformed[0][a-1] - transformed[1][b-1]) for a, b in pairs])
matrix_rmsd = float(np.sqrt(np.mean(distances ** 2)))
scores = {s['type']: s['value'] for s in result['summary']['scores']}
block_scores = {s['type']: s['value'] for s in block['summary']['scores']}
# Verify the reported score independently and retain the exported RCSB matrix.
x = np.array([data[1][2][b-1] for a, b in pairs])
y = np.array([data[0][2][a-1] for a, b in pairs])
xc, yc = x - x.mean(axis=0), y - y.mean(axis=0)
u, singular_values, vt = np.linalg.svd(xc.T @ yc)
if np.linalg.det(u @ vt) < 0:
    u[:, -1] *= -1
rotation = u @ vt
verified_rmsd = float(np.sqrt(np.mean(np.sum((xc @ rotation - yc) ** 2, axis=1))))
assert abs(verified_rmsd - block_scores['RMSD']) < 0.01, (verified_rmsd, block_scores)
identity = sum(target[a-1] == target[b-1] for a, b in pairs) / len(pairs)
assert abs(identity - scores['sequence-identity']) < 0.01

serial = 0
combined = ['HEADER    JCE SUPERPOSITION OF TWO PREDICTED MODELS',
            'REMARK   1 RCSB JCE, TRANSFORMATIONS FROM rcsb_jce_response.json',
            'REMARK   1 CHAIN A: ROSETTAFOLD2. CHAIN B: ALPHAFOLD2.',
            'REMARK   1 INPUT MODELS BOTH USE CHAIN A; B IS FOR VISUALIZATION.']
for model_lines, t, chain in zip(lines, transforms, ['A', 'B']):
    for line in model_lines:
        serial += 1
        xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        v = t[:3, :3] @ xyz + t[:3, 3]
        combined.append(f'{line[:6]}{serial:5d}{line[11:21]}{chain}{line[22:30]}'
                        f'{v[0]:8.3f}{v[1]:8.3f}{v[2]:8.3f}{line[54:]}')
    combined.append('TER')
combined.append('END')
(OUT / 'jce_superposed.pdb').write_text('\n'.join(combined) + '\n')

same_position = np.linalg.norm(transformed[0] - transformed[1], axis=1)
with (OUT / 'aligned_pairs.tsv').open('w') as f:
    writer = csv.writer(f, delimiter='\t')
    writer.writerow(['rosettafold2_residue', 'alphafold2_residue', 'ca_distance_angstrom'])
    writer.writerows((a, b, f'{v:.6f}') for (a, b), v in zip(pairs, distances))
with (OUT / 'per_residue.tsv').open('w') as f:
    writer = csv.writer(f, delimiter='\t')
    writer.writerow(['residue', 'amino_acid', 'rosettafold2_plddt', 'alphafold2_plddt',
                     'same_position_distance_after_jce_angstrom'])
    writer.writerows((i+1, target[i], data[0][3][i], data[1][3][i], f'{same_position[i]:.6f}') for i in range(100))

metrics = {
    'sequence_length': len(target),
    'method': 'jCE', 'rcsb_scores': scores,
    'aligned_ca_pairs': result['summary']['n_aln_residue_pairs'],
    'coverage_percent': result['summary']['aln_coverage'],
    'verified_ca_rmsd_angstrom': verified_rmsd,
    'ca_rmsd_with_exported_rcsb_matrix_angstrom': matrix_rmsd,
    'same_position_ca_rmsd_after_jce_angstrom': float(np.sqrt(np.mean(same_position ** 2))),
    'rosettafold2_mean_plddt': float(np.mean(data[0][3])),
    'alphafold2_mean_plddt': float(np.mean(data[1][3])),
    'rosettafold2_plddt_min_max': [float(data[0][3].min()), float(data[0][3].max())],
    'alphafold2_plddt_min_max': [float(data[1][3].min()), float(data[1][3].max())],
    'same_position_ca_distances_by_region': {
        label: {'mean': float(same_position[a-1:b].mean()), 'max': float(same_position[a-1:b].max())}
        for label, a, b in [('1-20', 1, 20), ('21-40', 21, 40), ('41-60', 41, 60),
                             ('61-80', 61, 80), ('81-100', 81, 100)]
    },
}
(OUT / 'metrics.json').write_text(json.dumps(metrics, indent=2))

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11})
fig, axes = plt.subplots(2, 1, figsize=(10, 6.5), sharex=True, constrained_layout=True)
residues = np.arange(1, 101)
axes[0].plot(residues, data[0][3], label='RoseTTAFold2', color='#f59e0b', lw=2)
axes[0].plot(residues, data[1][3], label='AlphaFold2', color='#2563eb', lw=2)
axes[0].axhline(70, color='0.5', ls=':', lw=1)
axes[0].set(ylabel='pLDDT', ylim=(0, 100), title='Уверенность моделей и различия после jCE')
axes[0].legend(loc='lower left', frameon=False)
axes[1].plot(residues, same_position, color='#334155', lw=1.8)
axes[1].set(xlabel='Номер аминокислотного остатка', ylabel='Расстояние Cα, Å', xlim=(1, 100))
for ax in axes:
    ax.grid(alpha=0.18)
fig.savefig(ROOT / 'visualization/confidence_and_distance.png', dpi=180)
plt.close(fig)
print(json.dumps(metrics, indent=2))
