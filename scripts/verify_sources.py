"""Verify every imported source file against its original archive digest."""
from pathlib import Path
import hashlib
import json

ROOT = Path(__file__).resolve().parents[1]
manifest = json.loads((ROOT / 'docs/source-import.json').read_text(encoding='utf-8'))
for entry in manifest['source_files']:
    path = (ROOT / entry['path']).resolve()
    if not path.is_relative_to(ROOT.resolve()):
        raise ValueError('Source path escapes repository')
    data = path.read_bytes()
    if len(data) != entry['bytes'] or hashlib.sha256(data).hexdigest() != entry['sha256']:
        raise ValueError('Source mismatch: ' + entry['path'])
print('Verified', len(manifest['source_files']), 'unchanged imported source files.')
