"""Compare all production decision lines, including every exceptional partition count."""
import hashlib
import json
import sys
from pathlib import Path

output = Path(sys.argv[1]).read_bytes().splitlines(keepends=True)
reference = Path(sys.argv[2])
assert output[0].startswith(b'first=') and output[-1].startswith(b'complete seconds=')
rows = b''.join(output[1:-1])
assert rows == reference.read_bytes()
metadata = json.loads(reference.with_suffix('.json').read_text())
assert metadata['sha256'] == hashlib.sha256(rows).hexdigest()
assert metadata['rows'] == len(output)-2
print(json.dumps(metadata))
