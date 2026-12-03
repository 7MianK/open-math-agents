"""Validate join logs, every planted rational configuration and finite search caps."""
import json
from fractions import Fraction
from math import gcd,prod
from pathlib import Path

HERE=Path(__file__).resolve().parent
def ints(name):return [tuple(map(int,l.split())) for l in (HERE/name).read_text().splitlines()]
def flags(l):return prod(p for j,p in enumerate((2,3,7)) if l>>j&1)
def read_control(name):
    rows=[]
    for line in (HERE/name).read_text().splitlines():
        prefix,*cols=line.split();assert prefix=="control"
        rows.append(tuple(map(int,cols)))
    return rows
def main():
    rows=ints('pairs-4000-100000.tsv')
    assert len(rows)==22302 and len(set(r[0] for r in rows))==len(rows)
    assert (HERE/'pairs-4000-10000.tsv').read_bytes()==(HERE/'pairs-4000-100000.tsv').read_bytes()
    for name in ('match','match-low','unrestricted','unrestricted-low','two-pairs'):
        assert (HERE/f'{name}.txt').read_text()==''
    f,a,b,c,n,u,v,d=read_control('match-control.txt')[0]
    assert f==4475 and sorted((a,b,c))==[1316,1806,4155]
    T=sum(x**6 for x in (a,b,c))+(Fraction(42*u,d)**6+Fraction(42*v,d)**6)
    assert T.denominator==1 and T!=f**6 and (T-f**6)%42**6==0
    planted={}
    for f,q,T,a,b,c,n,u,v,d in ints('unrestricted-control-input.txt'):
        planted[f,q]=T,sorted((a,b,c)),n
    found=set()
    for f,a,b,c,P,n,u,v,d in read_control('unrestricted-control.txt'):
        q=42//P;T,want,n0=planted[(f,q)]
        assert sorted((a,b,c))==want and n==n0
        assert a**6+b**6+c**6+Fraction(P*u,d)**6+Fraction(P*v,d)**6==T
        found.add((f,q))
    assert found==set(planted) and len(found)==7
    expected={};expected_two_different=0
    for f,l,r,a,i,j,T in ints('two-control-input.txt'):
        assert l&r==0
        P,R=42//flags(l),42//flags(r)
        assert a**6+P**6*rows[i][0]+R**6*rows[j][0]==T and (T-f**6)%42**6==0
        expected[f,a,l,r]=T,i,j
        expected_two_different+=rows[i][-1]!=rows[j][-1]
    found=set()
    for f,a,l,r,i,j in read_control('two-control.txt'):
        T,ii,jj=expected[f,a,l,r]
        assert (i,j)==(ii,jj) or (l==r and (i,j)==(jj,ii))
        x,u,v,d=rows[i];y,w,z,e=rows[j];P,R=42//flags(l),42//flags(r)
        assert a**6+sum(t**6 for t in (Fraction(P*u,d),Fraction(P*v,d),Fraction(R*w,e),Fraction(R*z,e)))==T
        found.add((f,a,l,r))
    assert found==set(expected) and len(found)==14
    expected11={}
    for l,r,f,a,u,v,w,z,S in ints('common11-control-input.txt'):
        assert S%11**6==0
        expected11[f,a,l,r]=S,(u,v,w,z)
    recovered=set()
    for f,a,l,r,u,v,w,z,d in read_control('common11.txt'):
        S,shape=expected11[f,a,l,r];P,R=42//flags(l),42//flags(r)
        B,C=Fraction(P**6*(u**6+v**6),d**6),Fraction(R**6*(w**6+z**6),d**6)
        assert B.denominator>1 and C.denominator>1 and B+C==Fraction(S,d**6)
        assert d==11 and (f**6-a**6-B-C)%42**6==0
        if (u,v,w,z)==shape:recovered.add((f,a,l,r))
    assert recovered==set(expected11)
    study={}
    for suffix,cap in [('two-pairs',max(x[0] for x in rows)),('common11',2*400**6)]:
        cov=ints(f'{suffix}.log')
        assert len(cov)==14
        for a,l,r,f,*counts in cov:
            P,R=42//flags(l),42//flags(r)
            mx=cap*(P**6+R**6)
            assert f**6-(f-1)**6<=mx<(f+1)**6-f**6
            assert (a|l|r)==7 and not((a&l)|(a&r)|(l&r))
        study[suffix]=max(x[3] for x in cov)
    g=ints('common11.log')
    summary=dict(records=len(rows),independent_dictionary_audit=json.loads((HERE/'audit.json').read_text()),integer_join_controls=[1,7],two_pair_control_partitions=14,two_controls_with_distinct_denominators=expected_two_different,common11_control_partitions=2,max_F=study,common11={"candidate_differences":sum(r[4] for r in g),"four_base_candidates":sum(r[5] for r in g)})
    (HERE/'verified.json').write_text(json.dumps(summary,separators=(',',':'))+'\n')
    print(summary)
if __name__=='__main__':main()
