"""Run original handoff checks without altering their scripts or records."""
from pathlib import Path
import hashlib
import json
import os
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ENV = dict(os.environ, PYTHONUTF8='1')
CHECKS = [
    ('overlap', 'r20-overlapping-pairs', ['check.py']),
    ('reciprocity-source', 'r20-reciprocity-result', ['verify.py', '--source', '../r13-free-pair']),
    ('gaussian-example', 'r20-gaussian-matrix', ['example.py']),
    ('gaussian-controls', 'r20-gaussian-matrix', ['check.py']),
    ('ap-census', 'r16-ap-tangent-census', ['verify.py']),
]

def main():
    records = []
    for name, directory, args in CHECKS:
        output = HERE / (name + '.log')
        started = time.monotonic()
        with output.open('w', encoding='utf-8') as log:
            result = subprocess.run([sys.executable, *args], cwd=ROOT / directory,
                                    env=ENV, stdout=log, stderr=subprocess.STDOUT)
        record = dict(name=name, command=[sys.executable, *args], directory=directory,
                      exit_code=result.returncode, elapsed_seconds=round(time.monotonic()-started, 3),
                      output_sha256=hashlib.sha256(output.read_bytes()).hexdigest())
        records.append(record)
        print(json.dumps(record), flush=True)
        if result.returncode:
            raise RuntimeError(f'{name} failed; inspect {output}')
    (HERE / 'reverification.json').write_text(json.dumps(records, indent=2)+'\n', encoding='utf-8')

if __name__ == '__main__':
    main()
