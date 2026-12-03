"""Verify complete RHS coverage, every counter, the million-base overlap and any witness."""
import hashlib, json, sys
from pathlib import Path
from run import ROOT, summary


def verify(last):
    first = 1000001
    assert last >= first and last % 5000 == 0
    hashes = hashlib.sha256()
    decisions = hashlib.sha256()
    counts = [0]*5
    base_rows = 0
    for f in range(first, last+1, 5000):
        j = f+4999
        path = ROOT / 'logs' / f'{f}-{j}.txt'
        result = summary(path, f, j, True)
        assert result == json.loads(path.with_suffix('.json').read_text())
        for k,n in enumerate(result['assignments']):counts[k] += n
        base_rows += result['rows']
        hashes.update(path.read_bytes())
        for row in path.read_bytes().splitlines(keepends=True):
            decisions.update(row.split(b' partitions', 1)[0] + b'\n')
        if result['witness']:
            print(result)
            return
    assert base_rows == last-first+1
    overlap = (ROOT / 'logs/999751-1000000.txt').read_bytes()
    older = ROOT.parent / 'beyond400/run-975001-1000000.txt'
    if older.exists():
        rows = [line for line in older.read_bytes().splitlines(keepends=True) if line.startswith(b'f=')]
        assert b''.join(rows[-250:]) == overlap
    assert hashlib.sha256(overlap).hexdigest() == '91b3eb50734c20aedc0ed6dff302e6f8e31b0e7d3dfb71fbea959a55a805fa43'
    extra = ROOT / 'v2-overlap.txt'
    if extra.exists():
        assert b''.join(extra.read_bytes().splitlines(keepends=True)[1:-1]) == overlap
    result = {'first':first,'last':last,'width':base_rows,'witness':None,'partition_assignment_counts':counts,
              'ordered_full_rows_sha256':hashes.hexdigest(),'ordered_decisions_sha256':decisions.hexdigest()}
    print(json.dumps(result, indent=2))


if __name__=='__main__':
    verify(int(sys.argv[1]))
