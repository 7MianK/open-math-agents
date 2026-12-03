"""Compare the C++ scanner against independent planted differences and random shapes."""
import itertools,math,random,subprocess,sys,tempfile
from pathlib import Path
from sympy import factorint
from verify_small import coeffs,forms,FiniteTest
from export_tables import mods

def main():
    binary,tables=sys.argv[1:3]
    rng=random.Random(354686)
    shapes=set()
    while len(shapes)<150:
        s=tuple(sorted(rng.choices(range(1,51),k=4)))
        if math.gcd(*s)==1:shapes.add(s)
    plants={}
    for f in range(2,51):
        for e in {1,f-1,rng.randrange(1,f)}:
            g=math.gcd(f,e)
            c=tuple(math.prod(int(p)**(v%6) for p,v in factorint(x).items()) for x in forms(f//g,e//g))
            plants.setdefault(f**6-e**6,set()).add(c)
    keys=sorted(set(plants)|{sum(x**6 for x in s) for s in shapes})
    with tempfile.TemporaryDirectory() as d:
        cases=Path(d)/'cases';cases.write_text(''.join(str(k)+'\n' for k in keys))
        output=subprocess.check_output([binary,tables,'1','50',str(cases)],text=True)
    expected={k:coeffs(k) for k in keys}
    actual={}
    for line in output.splitlines():
        k,n,v,*ws=map(int,line.split())
        assert len(expected[k])==n and len(ws)==4*v
        actual[k]={tuple(ws[i:i+4]) for i in range(0,len(ws),4)}
    for m in mods:
        p=min(factorint(m))
        t=FiniteTest(p,m)
        expected={k:{c for c in rows if t.passes(c)} for k,rows in expected.items()}
    assert actual==expected
    assert all(w<=actual[k] for k,w in plants.items())
    non_square=lambda r:math.isqrt(3*r[2]*r[3])**2!=3*r[2]*r[3]
    adversarial=sum(non_square(row) for rows in plants.values() for row in rows)
    assert adversarial
    print(len(shapes),'seeded true ratios and',len(plants),'planted coefficients verified assignment-for-assignment;',adversarial,'planted elliptically unobstructed.')
if __name__=='__main__':main()
