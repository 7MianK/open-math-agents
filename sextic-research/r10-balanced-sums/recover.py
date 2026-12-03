"""All primitive positive source pairs in row-specific denominator boxes."""
import argparse, json, subprocess, sys
from math import gcd, isqrt, prod
from pathlib import Path
from sympy import factorint, integer_nthroot
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'r10-linear-pencil'))
from cubic_lattice import vectors, crt_rows

def gp_rows(gp,rows):
    src='g=1+x^6+(1+x)^6;\n{go(ps)=print(vector(#ps,j,lift(Vec(polrootsmod(g,ps[j])))))};\n'
    src+=''.join('go('+str(list(p))+');\n' for _,p in rows)
    z=subprocess.run([gp,'-fq'],input=src,text=True,capture_output=True,check=True); assert not z.stderr,z.stderr
    roots=[json.loads(s) for s in z.stdout.splitlines()]
    assert len(roots)==len(rows)
    return roots

def cases():
    poss={}
    for f in ('candidates.jsonl','extended.jsonl'):
        for s in (HERE/f).read_text().splitlines():
            a,b,n,success,*data=json.loads(s)
            if not success: continue
            primes,exps=data[-2:]
            assert n==(a+b)**6-a**6-b**6==prod(p**e for p,e in zip(primes,exps))
            poss[a,b]=(n,dict(zip(primes,exps)))
    for x,y in [(1,2),(3,5),(5,19),(7,37)]:
        n=x**6+y**6+(x+y)**6
        poss[-x,-y]=(n,{int(p):int(e) for p,e in factorint(n).items()})
    return poss

def search(gp,scale):
    inp=cases()
    rows=[(prod(p**(e%6) for p,e in fac.items()),tuple(p for p,e in sorted(fac.items()) if p>2 and e%6)) for n,fac in inp.values()]
    rr=gp_rows(gp,rows);out=[]
    for ((a,b),(n,fac)),(coef,ps),rs in zip(inp.items(),rows,rr):
        assert all(len(v) and all((1+t**6+(1+t)**6)%p==0 for t in v) for p,v in zip(ps,rs))
        m,classes=crt_rows(ps,rs);H=scale*isqrt(m)
        tested=0;hits=[];other=[]
        divs={p:{coef*pow(u,6,p)%p for u in range(p)} for p in (7,13,19,31,37,43,61) if coef%p}
        for r in classes:
            for i,j in vectors(m,r,H):
                if not 0<i<=j:continue
                tested+=1; v=i**6+j**6+(i+j)**6
                if v%coef:continue
                k=v//coef
                if isqrt(k)**2==k:other.append(['square',i,j,isqrt(k)])
                if all(v%p in mask for p,mask in divs.items()):
                    u,ok=integer_nthroot(k,6)
                    if ok:
                        assert v==coef*u**6;hits.append([i,j,int(u)])
        if a<0:assert any(i==-a and j==-b for i,j,k in hits),(a,b,hits)
        out.append(dict(a=a,b=b,N=n,sixth_free=coef,H=H,classes=len(classes),tested=tested,hits=hits,squares=other))
    (HERE/'recover.jsonl').write_text(''.join(json.dumps(r)+'\n' for r in out))
    for name,sel in [('constructed',[r for r in out if r['a']>0]),('planted',[r for r in out if r['a']<0])]:
        print(name,len(sel),'bounds',min(r['H'] for r in sel),max(r['H'] for r in sel),'classes',sum(r['classes'] for r in sel),'vectors',sum(r['tested'] for r in sel),'square hits',sum(len(r['squares']) for r in sel),'sixth hits',sum(len(r['hits']) for r in sel))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--gp',default='gp');p.add_argument('--scale',type=int,default=4);o=p.parse_args();search(o.gp,o.scale)
