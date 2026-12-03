"""Release the right side and fifth summand for all maximal four-term clusters."""
from pathlib import Path
import json,subprocess,sys,shutil
from math import gcd,lcm,prod
from fractions import Fraction as Q
from sources import ROOT
sys.path.insert(0,str(ROOT.parent/'r13-free-pair'))
import descent
def run():
    rr=json.load((ROOT/'connected.json').open());out=[]
    for p,e,I,m in json.load((ROOT/'connected-top.json').open()):
        if len(I)!=4:continue
        ar=[Q(*rr[i][:2]) for i in I]
        l=lcm(*(q.denominator for q in ar))
        w=[int(l*a) for a in ar];g=gcd(*w);w=[a//g for a in w]
        n=sum(a**6 for a in w)
        out.append([p,I,w,n])
    assert len({r[-1] for r in out})==len(out)
    gp=shutil.which('gp') or '/tmp/sextic-pari/usr/bin/gp'
    fs=descent.factors(gp,[r[-1] for r in out]);descent.certify_primes(gp,{p for f in fs.values() for p,e in f})
    inp=''.join(str(n)+' '+str(len(f))+' '+' '.join(str(z) for term in f for z in term)+'\n' for n,f in fs.items())
    (ROOT/'release-input.txt').write_text(inp)
    exe='/tmp/r15-ratio-released'
    subprocess.run(['g++','-std=c++17','-O3',str(ROOT.parent/'r14-seven-compression'/'released.cpp'),'-lgmpxx','-lgmp','-o',exe],check=True)
    result=subprocess.run([exe,str(ROOT.parent/'shape-64'/'tables.txt')],input=inp,text=True,capture_output=True,check=True)
    records=[list(map(int,l.split())) for l in result.stdout.splitlines()]
    assert [r[0] for r in records]==[r[-1] for r in out]
    (ROOT/'quartets.json').write_text(json.dumps(out)+'\n')
    (ROOT/'released.txt').write_text(result.stdout)
    print('quartets',len(out),'raw',sum(r[1] for r in records),'after modular test',sum(r[2] for r in records),'potential',sum(r[3] for r in records),[r[:4] for r in records if r[3]])
if __name__=='__main__':run()
