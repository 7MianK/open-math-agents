"""Write squareclass-compatible residue directions for the joint 2- and 3-descent."""
import json
import subprocess
import sys
from batch import HERE,GP
ids={45,307,603,848,1065,1705,1905,2693,3003,3647,3726}
out={}
for line in (HERE/'final.jsonl').read_text().splitlines():
    r=json.loads(line);i=r['i']
    if i not in ids:continue
    n=r['N'];pairs=r['remaining'];B=int(sys.argv[1]) if len(sys.argv)>1 else 157
    prog=f'read("directions.gp");print(directions({n},{pairs},primes([5,{B}])));\n'
    p=subprocess.run([GP,'-fq','-s','128M'],cwd=HERE,text=True,input=prog,capture_output=True)
    assert not p.stderr,p.stderr
    out[i]=dict(N=n,allowed=json.loads(p.stdout))
assert set(out)==ids
(HERE/'joint-directions.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
