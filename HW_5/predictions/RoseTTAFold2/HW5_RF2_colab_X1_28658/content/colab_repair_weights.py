#@title RF2_apr23 weights
import os
import hashlib
import shutil
import subprocess
import tarfile
from pathlib import Path

if globals().get('RF2_RESTART_REQUIRED', False):
    raise RuntimeError('Restart session, then run all cells from Environment.')

os.chdir('/content')
rf2_weights = Path('/content/RF2_apr23.pt')
rf2_expected_sha256 = '95201efd99fb74acba89f8644b387238e68fec6218e8312ac7723ffc4f899d86'

def rf2_file_sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(4 * 1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()

if not rf2_weights.is_file() or rf2_file_sha256(rf2_weights) != rf2_expected_sha256:
    rf2_archive = Path('/content/RF2_apr23.tgz')
    rf2_archive_part = Path('/content/RF2_apr23.tgz.part')
    subprocess.run([
        'curl', '--fail', '--location', '--retry', '3', '--retry-delay', '3',
        '--connect-timeout', '30',
        'https://files.ipd.uw.edu/dimaio/RF2_apr23.tgz',
        '--output', str(rf2_archive_part)
    ], check=True)
    rf2_weights_part = Path('/content/RF2_apr23.pt.part')
    with tarfile.open(rf2_archive_part, 'r:gz') as archive:
        member = archive.getmember('weights/RF2_apr23.pt')
        assert member.isfile() and member.size == 1177771785
        with archive.extractfile(member) as source, rf2_weights_part.open('wb') as target:
            shutil.copyfileobj(source, target)
    assert rf2_file_sha256(rf2_weights_part) == rf2_expected_sha256, 'Checkpoint checksum mismatch'
    rf2_weights_part.replace(rf2_weights)
    rf2_archive_part.replace(rf2_archive)

print('Weights OK:', rf2_weights, rf2_weights.stat().st_size, 'bytes')
