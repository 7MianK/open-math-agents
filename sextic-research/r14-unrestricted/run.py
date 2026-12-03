"""Stream a contiguous exact run to independent, resumable 5,000-RHS journals."""
from pathlib import Path
import hashlib, json, re, subprocess, sys

ROOT = Path(__file__).resolve().parent
ROW = re.compile(r'f=(\d+) (NONE|FOUND) partitions (\d+) (\d+) (\d+) (\d+) (\d+)((?: \d+)*)\n')


def summary(path, first, last, complete):
    counts = [0]*5
    expected = first
    digest = hashlib.sha256()
    witness = None
    for line in path.read_bytes().splitlines(keepends=True):
        hit = ROW.fullmatch(line.decode())
        assert hit and int(hit[1]) == expected
        for k in range(5):
            counts[k] += int(hit[3+k])
        coordinates = list(map(int, hit[8].split()))
        if hit[2] == 'FOUND':
            assert len(coordinates) == 5 and min(coordinates)>0
            assert sum(v**6 for v in coordinates) == expected**6
            witness = coordinates
        else:
            assert not coordinates
        digest.update(line)
        expected += 1
    if complete:
        assert expected == last+1 or witness
    return dict(first=first, last=expected-1, rows=expected-first,
                assignments=counts, sha256=digest.hexdigest(), witness=witness)


def record(path, state):
    pending = path.with_suffix('.json.tmp')
    pending.write_text(json.dumps(state)+'\n')
    pending.replace(path.with_suffix('.json'))


def run(executable, start, stop):
    path = None
    ds = ROOT / 'logs'
    ds.mkdir(exist_ok=True)
    intervals = []
    i = start
    while i <= stop:
        j = min(stop, ((i-1)//5000+1)*5000)
        intervals.append((i, j))
        i = j+1
    pending = []
    for first,last in intervals:
        path=ds/f'{first}-{last}.txt'
        if path.exists():
            # A shutdown can interrupt the last OS write. Discard only its
            # incomplete final line; every retained complete line is checked.
            with path.open('rb+') as journal:
                journal.seek(0, 2)
                length = journal.tell()
                if length:
                    journal.seek(max(0, length-512))
                    block = journal.read()
                    if not block.endswith(b'\n'):
                        boundary = block.rfind(b'\n')
                        assert boundary >= 0 or length < 512
                        journal.truncate(length-len(block)+boundary+1)
            state=summary(path,first,last,False)
            if state['witness']:
                record(path,state)
                print(state);return state
            if state['last']==last:
                record(path,state)
                continue
        else:
            state=dict(last=first-1)
        pending.append((first,last,state['last']+1))
    if not pending:return
    for i in range(1,len(pending)):
        prev = pending[i-1]
        cur = pending[i]
        if cur[2] != prev[1]+1:
            hit=run(executable,start,prev[1])
            if hit:return hit
            return run(executable,cur[0],stop)
    initial = pending[0][2]
    proc=subprocess.Popen([executable, str(initial), str(stop)], stdout=subprocess.PIPE,text=True)
    assert proc.stdout
    header=proc.stdout.readline()
    assert header.startswith(f'first={initial} last={stop} ')
    for first,last,f0 in pending:
        file=ds/f'{first}-{last}.txt'
        with file.open('a', buffering=1) as out:
            for f in range(f0,last+1):
                line=proc.stdout.readline()
                hit=ROW.fullmatch(line)
                assert hit and int(hit[1])==f
                out.write(line)
                if hit[2]=='FOUND':
                    out.flush()
                    state=summary(file,first,last,True)
                    record(file,state)
                    print(state,flush=True);assert proc.wait()==0;return state
        state=summary(file,first,last,True)
        record(file,state)
        print(state,flush=True)
    assert proc.stdout.readline().startswith('complete seconds=')
    assert proc.wait()==0


if __name__=='__main__':
    run(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
