"""Obstruct the normalized triple 2,9,16 via the image of a rank-one group at 19."""
from fractions import Fraction
from pathlib import Path
import json,os,subprocess

def main():
    k=179
    B=-432*k*k
    P=(Fraction(252588,289),Fraction(125623188,4913))
    assert P[1]**2==P[0]**3+B
    gp='e=ellinit([0,'+str(B)+']); r=ellrank(e); t=elltors(e); print([r[1],r[2],t[1]]);\n'
    res=subprocess.run([os.environ.get('GP','gp'),'-fq'],input=gp,text=True,capture_output=True,check=True)
    assert not res.stderr and json.loads(res.stdout)==[1,1,1]
    def row(p):
        pts={(x,y) for x in range(p) for y in range(p) if (y*y-x**3-B)%p==0}
        G=[v.numerator*pow(v.denominator,-1,p)%p for v in P]
        x,y=G;m=3*x*x*pow(2*y,-1,p)%p
        r=(m*m-2*x)%p;s=(m*(x-r)-y)%p
        return len(pts)+1,tuple(G),(r,s)
    assert row(5)==(6,(2,1),(2,4))
    assert row(19)==(27,(10,3),(10,16))
    p=19
    assert 2**3+9**3+16**3==27*k
    S=27*k;T=(2*9)**3+(2*16)**3+(9*16)**3
    assert 2*T==6049168 and 2*S==9666
    sixths={pow(x,6,p) for x in range(p)}
    cubes={pow(x,3,p) for x in range(1,p)}
    assert 2*S%p not in cubes
    candidates=[]
    for x,y in row(p)[1:]:
        a=(y-36*k)*pow(2*x,-1,p)%p
        r=(2*S*a**3+2*T)%p;candidates.append((a,r))
        assert r not in sixths
    print('Rank bounds [1,1], trivial rational torsion; good reductions at 5 and 19:',row(5),row(19))
    print('Affine residues (U, required sixth power):',candidates,'; 2S mod 19 =',(2*S)%p,'is not a cube.')
if __name__=='__main__':main()
