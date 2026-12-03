"""Replay all rational-scale exclusions. Requirements: Python 3, SymPy, PARI/GP."""
from collections import Counter
from itertools import combinations_with_replacement
from math import gcd
from pathlib import Path
import json,os,subprocess
from local import cert,obstruction,PTESTS
from last import main as terminal

root=Path(__file__).resolve().parent
def gp(payload):
    result=subprocess.run([os.environ.get('GP','gp'),'-s','256M','-q','-f'],input=payload,
                          text=True,capture_output=True,check=True)
    if result.stderr:raise RuntimeError(result.stderr)
    return [json.loads(line) for line in result.stdout.splitlines() if line.startswith('[')]

def main():
    rows=json.loads((root/'rank-cases.json').read_text())
    elliptic={tuple(s[:3]) for s in rows}
    single=(13,17,25)
    assert len(elliptic)==len(rows)==29 and single not in elliptic
    shapes=set(s for s in combinations_with_replacement(range(1,31),3) if gcd(*s)==1)
    assert len(shapes)==4027 and elliptic<shapes
    counts=Counter()
    for s in shapes-elliptic-{single}:
        T=sum(x*x for x in s);S=sum(x**6 for x in s)
        hit=cert(s) or next(((p,k) for p,k in [(5,4),(41,2)] if obstruction(T,S,p,k)),None)
        if not hit:raise ValueError(s)
        counts[hit]+=1
    print('Local-shape exclusions by prime and precision:',sorted(counts.items()))
    print('Local total:',sum(counts.values()))
    # Planted exact points with both integer and nonintegral U, independent
    # of whether S itself is represented by a sum of three sixth powers.
    for f,u,e in [(5,3,1),(7,4,5),(9,6,7),(17,8,11)]:
        T=f*f-u*u;S=f**6-u**6-e**6
        assert all(not obstruction(T,S,p,k) for p,k in PTESTS+[(5,4),(41,2)] if T**3!=S)
    # Plant U=1/z, F=(1+z^6)/z and E=1. The resulting T,S are integral.
    # At p|z the affine chart for U misses the true point; the pole chart must retain it.
    for z in [2,3,5,7]:
        numerator=1+z**6
        T=(numerator**2-1)//z**2
        S=(numerator**6-1)//z**6-1
        assert all(not obstruction(T,S,p,k) for p,k in PTESTS+[(5,4),(41,2)])
    payload=(root/'ranks.gp').read_text()+'\ncheckplants();\nrows='+json.dumps(rows)+';\nfor(i=1,#rows,[b,c,d,j]=rows[i];certify(b,c,d,j));\n'
    results=gp(payload)
    assert len(results)==len(rows)
    assert all(tuple(out[:4])==tuple(row) and out[4:6]==[0,0] for row,out in zip(rows,results))
    print('Rank-zero and full-torsion certificates:',len(results))
    print('Rank records',results)
    terminal()
    results=gp((root/'last.gp').read_text())
    assert results[0]==[1,1] and [row[0] for row in results[1:]]==[740772,19514543643600]
    assert all(row[2][0:2]==[0,0] and row[3][0]<=2 for row in results[1:])
    print('Terminal rank certificates:',results[1:])
    print('Excluded at all rational scales:',sum(counts.values())+len(rows)+1,'of',len(shapes))
if __name__=='__main__':main()
