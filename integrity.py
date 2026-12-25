"""Verify the files listed in this edition. Extra local files are ignored."""
from hashlib import sha256
from pathlib import Path

root = Path(__file__).resolve().parent
seen = set()
for entry in (root / 'SHA256SUMS').read_text(encoding='utf8').splitlines():
    target, name = entry.split('  ', 1)
    path = (root / name).resolve()
    if not path.is_relative_to(root) or path in seen or sha256(path.read_bytes()).hexdigest() != target:
        raise SystemExit('Invalid file or entry: ' + name)
    seen.add(path)
if len(seen) != 15:
    raise SystemExit('Expected 15 listed files')
print('Verified', len(seen), 'listed files')
