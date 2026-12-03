"""Certify failure of projectively square tangent coordinates modulo 25."""
from itertools import product
from pathlib import Path
import json


def forms(r,m,n):
    # Divide the marked bases by the 5-adic unit B. Then A=r and F=r+1.
    P=((1+r)**2, -r*r, -1)
    x,y,z=P
    D=(-m*y**3-n*z**3,m*x*x*y,n*x*x*z)
    G=sum(q**3 for q in D)
    J=3*sum(b*q*q for b,q in zip(P,D))
    return [(G*b-J*q)%25 for b,q in zip(P,D)]+[G%25]


def clash(q):
    return any(z%5 for z in q) and any(z%5==0 and z!=0 for z in q)


def main():
    unit_ratios=[r for r in range(25) if r*(r+1)%5]
    chart=[(i,1) for i in range(25)]+[(1,i) for i in range(0,25,5)]
    certified=[r for r in unit_ratios if all(clash(forms(r,m,n)) for m,n in chart)]
    if certified!=[11,16]:
        raise ValueError('incorrect excluded residue classes')
    tests=0
    for r in certified:
        for m,n in product(range(25),repeat=2):
            if m%5 or n%5:
                if not clash(forms(r,m,n)):
                    raise ValueError('unexpected primitive direction')
                tests+=1
    rows=json.loads((Path(__file__).resolve().parents[2]/'two-linear/five-million.json').read_text())['rows']
    using=sum(f*a*b%5!=0 and a*pow(b,-1,25)%25 in certified for f,a,b,n in rows)
    f,a,b,n=next(row for row in rows if row[0]==615313)
    if a*pow(b,-1,25)%25 != 16 or f!=a+b:
        raise ValueError('final seed mismatch')
    print(f'All {len(chart)} projective directions modulo 25 clash at ratios {certified}.')
    print(f'Checked {tests} primitive affine representatives for the two classes.')
    print(f'The scale-free mod-25 obstruction excludes {using} of the 437 tangent planes.')
    print('F=615313 has A/B = 16 (mod 25).')


if __name__=='__main__':
    main()
