"""Self-contained replay for 4,027 four-cube seeds. Requires Python and PARI/GP."""
from collections import Counter
from itertools import combinations_with_replacement
from math import gcd,isqrt
from pathlib import Path
import json,os,subprocess
from local import obstruct
import terminal
root=Path(__file__).resolve().parent

def values(s):
    x,y,z=s
    return x**3+y**3+z**3,(x*y)**3+(x*z)**3+(y*z)**3

def prime(p):
    return p>=2 and all(p%j for j in range(2,isqrt(p)+1))

def main():
    shapes={row for row in combinations_with_replacement(range(1,31),3) if gcd(*row)==1}
    assert len(shapes)==4027
    ranks=json.loads((root/'curves.json').read_text())
    planes={tuple(vals[:3]):vals[-1] for vals in ranks}
    terminal_shape=(2,9,16)
    assert len(planes)==12 and terminal_shape not in planes
    primes=[(2,7),(3,5),(7,3),(13,2),(19,2),(31,2),(37,1),(43,1),
            (61,1),(67,1),(73,1),(79,1),(97,1),(5,3),(11,2)]
    assert all(prime(p) for p,k in primes)
    exceptional={(3,6,26):103,(20,24,27):41507}
    hits=Counter()
    for s in shapes-set(planes)-{terminal_shape}-set(exceptional):
        S,P=values(s)
        cert=next(((p,k) for p,k in primes if obstruct(S,P,p,k)),None)
        if not cert:raise ValueError(s)
        hits[cert]+=1
    print('Local certificate counts:',sorted(hits.items()))
    assert sum(hits.values())==4012
    for s,p in exceptional.items():
        S,P=values(s)
        assert prime(p) and S%p==0 and S%(p*p)!=0 and P%p!=0
        sixths={pow(i,6,p) for i in range(p)}
        assert 2*P%p not in sixths
        # For v_p(U) negative, the term 2S U^3 is uniquely smallest and has
        # valuation 1+3v_p(U), which cannot be a multiple of six.
        print('Ramified exclusion:',s,p,'valuation of S = 1; 2P residue',2*P%p)
    models=[]
    for s,index in planes.items():
        S,P=values(s)
        a,b,c=[(1,-1,S),(1,-2*S,2*P),(1,-2*S,2*(P-S*S)),(S,-2*P,2*(S*S-P))][index-1]
        assert a>0 and b<0 and c!=0
        B=(4*a*b*c)**2
        models.append(B)
        # Verify the map algebra by direct numerical substitution at a planted
        # arbitrary positive point (l,r); c' here is defined by that point.
        l,r=3,5;c1=a*l**3+b*r**3
        assert (4*a*b*(a*l**3-b*r**3))**2==(-4*a*b*l*r)**3+(4*a*b*c1)**2
    inp='bs='+json.dumps(models)+';\nfor(j=1,#bs,E=ellinit([0,bs[j]]);R=ellrank(ellminimalmodel(E));t=elltors(E);print([R[1],R[2],t[1],t[3]]));\n'
    run=subprocess.run([os.environ.get('GP','gp'),'-q','-f','-s','256M'],input=inp,text=True,
                       check=True,capture_output=True)
    assert not run.stderr,run.stderr
    results=[json.loads(line)for line in run.stdout.splitlines()]
    assert len(results)==12
    for s,B,info in zip(planes,models,results):
        low,high,order,generators=info
        assert (low,high,order)==(0,0,3) and generators[0][0]==0 and generators[0][1]**2==B
        print('Rank and torsion:',s,planes[s],low,high,order)
    terminal.main()
    print('All 4027 primitive base triples through 30 excluded at arbitrary rational scale.')
if __name__=='__main__':main()
