"""Validate complete denominator coverage, local exclusions, digests and controls."""
from pathlib import Path
from hashlib import sha256
from itertools import product
import json
from generate import seed,controls
ROOT=Path(__file__).resolve().parent
for p,m in [(2,8),(3,9)]+[(p,p) for p in (7,31,67,79,139,223)]:
    allpow={pow(w,6,m) for w in range(m)};units={pow(w,6,m) for w in range(m) if w%p}
    assert not any((a+b+c)%m==0 for a,b,c in product(units,allpow,allpow))
answer=json.loads((ROOT/'coverage.json').read_text());parts=[];totals=[0,0,0,0]; digest=sha256()
for lo,hi in ((1,16),(17,256),(257,600),(601,1024)):
    raw=(ROOT/f'run-{lo}-{hi}.txt').read_bytes();digest.update(raw);rows=raw.decode().splitlines()
    summary=json.loads((ROOT/f'summary-{lo}-{hi}.json').read_text());assert len(rows)==hi-lo+1 and summary['n']==seed() and summary['rows_sha256']==sha256(raw).hexdigest()
    counts=[0,0,0,0]
    for d,line in enumerate(rows,lo):
        terms=line.split();assert terms[0]==f'd={d}'
        bad=next((p for p in (2,3,7,31,67,79,139,223) if d%p==0),None)
        if bad:assert terms[1:]==['LOCAL',str(bad)];counts[0]+=1
        else:
            assert terms[1]=='SEARCHED' and len(terms)==5 and terms[4]=='0';counts[1]+=1;counts[2]+=int(terms[2]);counts[3]+=int(terms[3])
    assert counts==[summary[k] for k in ('locally_excluded','exhaustively_searched','z_candidates','y_candidates')]
    totals=[x+y for x,y in zip(totals,counts)];parts+=rows
assert totals==[answer[k] for k in ('local','searched','z_candidates','y_candidates')]==[752,272,799783,0]
assert digest.hexdigest()==answer['rows_sha256'] and len(parts)==1024 and not answer['witnesses']
ctrl=(ROOT/'controls.out').read_text().splitlines();assert len(ctrl)==len(controls())==12
for line,(n,d,x,y,z) in zip(ctrl,controls()):assert line.startswith(f'd={d} PLANTED ') and int(line.split()[-1])>=1
for c in json.loads((ROOT/'crosscheck.json').read_text()):assert parts[c['denominator']-1]==f"d={c['denominator']} SEARCHED {c['z_candidates']} {c['y_candidates']} {len(c['hits'])}"
print('1,024 denominators verified; 752 local exclusions, 272 searches, 799,783 outer candidates, zero inner candidates, 12 planted solutions.')
