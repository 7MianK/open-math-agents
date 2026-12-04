"""Build the incremental handoff. Extract its entries into sextic-research/.
Original r20/r16 directories and SymPy remain prerequisites for some checks.
"""
from pathlib import Path
import hashlib
import json
import zipfile

HERE = Path(__file__).resolve().parent
FILES = [
    'README-zh.md', 'certificate-audit.md', 'coverage-audit.md',
    'joint_check.py', 'safe_pair_check.py', 'reverify.py', 'package_results.py',
    'audit_controls.py', 'audit-controls-result.json',
    'joint-result.json', 'safe-pair-result.json', 'reverification.json',
    'source-integrity.json', 'overlap.log', 'reciprocity-source.log',
    'gaussian-example.log', 'gaussian-controls.log', 'ap-census.log',
]


def main():
    dest = HERE.parent.parent/'sextic-r21-joint-constraints.zip'
    assert not dest.exists(), 'Refuse to overwrite an existing handoff archive'
    manifest = {}
    for name in FILES:
        path = HERE/name
        assert path.is_file(), name
        manifest[name] = hashlib.sha256(path.read_bytes()).hexdigest()
    manifest_path = HERE/'artifact-manifest.json'
    assert not manifest_path.exists(), 'Refuse to overwrite existing manifest'
    manifest_path.write_text(json.dumps(manifest,indent=2)+'\n',encoding='utf-8')
    with zipfile.ZipFile(dest,'w',zipfile.ZIP_DEFLATED) as archive:
        for name in FILES+['artifact-manifest.json']:
            archive.write(HERE/name, 'r21-joint-constraints/'+name)
        archive.write(HERE.parent/'handoff-extraction.json', 'handoff-extraction.json')
    with zipfile.ZipFile(dest) as archive:
        assert archive.testzip() is None
        for name, digest in manifest.items():
            assert hashlib.sha256(archive.read('r21-joint-constraints/'+name)).hexdigest() == digest
    print('Archive:', dest.name)
    print('Bytes:', dest.stat().st_size)
    print('SHA256:', hashlib.sha256(dest.read_bytes()).hexdigest())


if __name__ == '__main__':
    main()
