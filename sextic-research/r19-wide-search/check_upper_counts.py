"""Direct arbitrary-precision congruence enumeration for the ten upper-window targets."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'r14-unrestricted'))
from count_controls import counts
from hashlib import sha256
import json
p=Path('upper-window.out'); rows=p.read_text().splitlines()[1:-1]
assert len(rows)==10
for f,line in enumerate(rows,2999991):
    parts=line.split(); assert parts[0]==f'f={f}' and parts[2]=='partitions'
    actual=counts(f)
    assert list(map(int,parts[3:8]))==actual
    if parts[1]=='FOUND':
        vals=list(map(int,parts[8:])); assert len(vals)==5 and min(vals)>0 and sum(v**6 for v in vals)==f**6
    else: assert parts[1]=='NONE' and len(parts)==8
    print(f,*actual,flush=True)
print('agrees for all ten heights; ordered row SHA-256',sha256(('\n'.join(rows)+'\n').encode()).hexdigest())
