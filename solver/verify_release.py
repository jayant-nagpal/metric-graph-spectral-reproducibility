"""Verify the recorded v1 source, documentation and fixture hashes."""
import hashlib,json
from pathlib import Path

ROOT=Path(__file__).resolve().parent

def verify_release(root=ROOT):
    root=Path(root).resolve()
    manifest=json.loads((root/'MANIFEST_SHA256.json').read_text())
    if manifest['version']!='1.0.0':raise ValueError('Unexpected release version')
    for name,expected in manifest['files'].items():
        target=(root/name).resolve()
        if root not in target.parents:raise ValueError('Unsafe manifest path')
        if not target.is_file() or hashlib.sha256(target.read_bytes()).hexdigest()!=expected:
            raise ValueError('Release file missing or changed: '+name)
    return len(manifest['files'])

if __name__=='__main__':
    print('Verified v1.0.0:',verify_release(),'recorded files. Generated runs are not part of the source seal.')
