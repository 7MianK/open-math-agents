"""Verify one obstructing cyclic algebra for every everywhere-soluble twist."""
import json,subprocess,sys
from pathlib import Path

base=Path(__file__).resolve().parent
rows=[json.loads(line) for line in (base.parent/'ternary-brauer-r8'/'factors.jsonl').read_text().splitlines()]
places={3:75265061888692065153457,8:37,71:27480908937316392263699137,92:1493,
        182:577,293:191,411:17,425:101}
local=[json.loads(line) for line in (base/'cyclic-local.jsonl').read_text().splitlines()]
assert {i for i,certificate in local if isinstance(certificate,dict)}==set(places)
ps=list(places.values())
cmd='qq='+str(ps)+';for(i=1,#qq,q=qq[i];print([q,#polrootsmod(x^3+15*x^2+15*x+33,q)]));\n'
result=subprocess.run([sys.argv[1],'-fq'],input=cmd,text=True,capture_output=True,check=True)
assert not result.stderr
roots=dict(json.loads(line) for line in result.stdout.splitlines())
assert set(roots)==set(ps)
print('row, sole nonzero place q, v2(alpha), vq(N), alpha')
for i,q in places.items():
    n,p,e=rows[i]
    d=dict(zip(p,e,strict=True))
    assert not any(r%3==1 and v%6 in (2,4) for r,v in d.items())
    assert q not in (2,3,11) and d[q]%6 and roots[q]==0
    k=next(a for a in range(3) if (2**a*q)%9 in (1,8))
    assert k==0 or d.get(2,0)%6==1
    print(i,q,k,d[q],2**k*q)
