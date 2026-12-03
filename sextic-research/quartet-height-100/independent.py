"""Independent Python control against the larger-height C++ row generator."""
from pathlib import Path
import json,random,subprocess,tempfile,sys
from math import gcd,prod
from sympy import factorint
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'cyclotomic'))
from verify_small import coeffs,forms,FiniteTest
from export_tables import mods
def support(n):return {int(p) for p,e in factorint(n).items() if p>2 and e%3}
rng=random.Random(437851)
shapes={(6,10,16,51)}
while len(shapes)<128:
    s=sorted(rng.choices(range(1,101),k=4))
    if gcd(*s)==1 and s[-1]>50:shapes.add(tuple(s))
plants={}
for f in range(51,101):
    for e in {1,f-1,rng.randrange(1,f)}:
        d=gcd(f,e)
        k=(f//d)**6-(e//d)**6
        r=tuple(prod(int(p)**(j%6) for p,j in factorint(N).items()) for N in forms(f//d,e//d))
        ed=[2,73,4861]
        assert support(r[0]*r[2])-set(ed) and support(r[1]*r[3])-set(ed)
        assert not (support(r[0]*r[2]) & support(r[1]*r[3]))
        plants.setdefault(k,set()).add(r)
ks=set(plants)|{sum(x**6 for x in s) for s in shapes}
with tempfile.TemporaryDirectory() as tmp:
    inp=Path(tmp)/'inputs'
    inp.write_text('\n'.join(map(str,ks))+'\n')
    out=subprocess.check_output(['./compare','tables.txt','1','100',str(inp)],text=True)
expected={k:coeffs(k) for k in ks}
seen={}
for l in out.splitlines():
    k,n,v,*ws=map(int,l.split());assert n==len(expected[k]) and len(ws)==4*v
    seen[k]={tuple(ws[i:i+4]) for i in range(0,len(ws),4)}
for m in mods:
    test=FiniteTest(min(factorint(m)),m)
    expected={k:{c for c in rows if test.passes(c)} for k,rows in expected.items()}
assert seen==expected
for k,rows in plants.items():assert rows<=seen[k]
print(len(shapes),'larger-height primitive shapes and',len(plants),'planted sixth-power differences matched assignment for assignment; all planted coefficient rows passed the strongest cube-class test.')
