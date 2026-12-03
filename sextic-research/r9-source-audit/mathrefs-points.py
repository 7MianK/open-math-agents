"""Direct projective point counts for every rational torus twist at p=7 and 19."""
from itertools import product
from collections import Counter
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'r9-source-descent'))
import lattice

def test(p):
    g=next(g for g in range(2,p) if len({pow(g,j,p) for j in range(p-1)})==p-1)
    coeffs=[pow(g,e,p) for e in range(6)]
    ks=list(product(range(1,6),repeat=3))
    ks=[((-sum(k))%6,*k) for k in ks if sum(k)%6]
    assert len(ks)==105
    z=lattice.U
    jac={k:tuple(int(p*t) for t in lattice.frob(k,p)) for k in ks}
    # Frequency of p-residues of c*x^6, allowing x=0, multiplied across four coordinates
    distributions=[Counter(c*pow(x,6,p)%p for x in range(p)) for c in coeffs]
    nchecked=0
    for exps in product(range(6),repeat=3):
        freq=[0]*p
        freq[0]=1
        for exponent in (0,*exps):
            nxt=[0]*p
            for t,m in distributions[exponent].items():
                for x,n in enumerate(freq):
                    nxt[(x+t)%p]+=n*m
            freq=nxt
        npoints=(freq[0]-1)//(p-1)
        value=(0,0)
        for k in ks:
            phase=sum(a*b for a,b in zip(k[1:],exps))
            value=lattice.add(value,lattice.mul(jac[k],z[-phase%6]))
        assert value==(npoints-(1+p+p*p),0),(p,exps,npoints,value)
        nchecked+=1
    print(f'p={p}: {nchecked} diagonal twists, all unnormalized count traces agree.')
for p in (7,19):
    test(p)
