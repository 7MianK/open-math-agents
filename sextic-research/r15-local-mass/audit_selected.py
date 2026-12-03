"""Exact final decision replay, plus direct CRT partition counts at six heights."""
from pathlib import Path
import sys,json,hashlib
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'r14-unrestricted'))
from count_controls import counts
from fractions import Fraction
from math import gcd
rows=[line.split() for line in Path('targets-4096.txt').read_text().splitlines()]
actual=[line.split() for line in Path('selected-4096.txt').read_text().splitlines()]
assert len(actual)==len(rows)==4096
ps=[tuple(map(int,r.split())) for r in Path('good-100000.txt').read_text().splitlines() if 11<=int(r.split()[0])<=397]
assert len({int(r[0]) for r in rows})==len(rows)
ranking=[];cases=[]
for i,((f,a,b),decision) in enumerate(zip(rows,actual,strict=True)):
    f=int(f);q=Fraction(int(a),int(b))
    assert 1600001<=f<=2020590 and gcd(f,42)==1
    weight=Fraction(1)
    for p,u,z in ps:
        if f%p==0:weight*=Fraction(z,u)
    assert q==weight and int(decision[0])==f
    ranking.append((q,-f))
    if decision[1]=='FOUND':
        terms=list(map(int,decision[7:]));assert len(terms)==5 and min(terms)>0 and sum(x**6 for x in terms)==f**6
        print(f,terms);raise SystemExit(0)
    assert decision[1]=='NONE' and len(decision)==7
    if i in (0,1,137,1365,2731,4095):
        expected=counts(f)
        assert expected==list(map(int,decision[2:]))
        cases.append([f,*expected])
assert ranking==sorted(ranking,reverse=True)
print(json.dumps(dict(targets=len(rows),first=min(int(r[0]) for r in rows),last=max(int(r[0]) for r in rows),witness=None,verified_samples=cases,decisions_sha256=hashlib.sha256(Path('selected-4096.txt').read_bytes()).hexdigest()),indent=2))
