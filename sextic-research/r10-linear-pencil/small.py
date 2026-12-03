"""Find small everywhere-locally-soluble unrestricted fixed-sum fibres."""
import argparse,json,math,subprocess
from functools import lru_cache
from pathlib import Path
from sympy import primerange
from progressions import HERE,load,smooth_residues
def wild_mask(n,p):
    e=0
    while n%p==0:n//=p;e+=1
    m=p**(e%6+(3 if p==2 else 2))
    target=n*p**(e%6)%m
    good={s for s in range(m) if any((1+x**6+(s-x)**6)%m==target for x in range(m))}
    return m,good
@lru_cache(maxsize=None)
def ram_mask(p):
    return {(x+y)%p for x in range(p) for y in range(p) if (1+x**6+y**6)%p==0 and (x**5-y**5)%p}
def filter_rows(n,pr,es,maximum,count):
    masks=[wild_mask(n,p) for p in (2,3)]
    large=[]
    for p in sorted(set(pr)|set(primerange(5,401))):
        if p<5:continue
        e=es[pr.index(p)] if p in pr else 0
        if p>400:
            if e%6:large.append(p)
        elif e%6:masks.append((p,ram_mask(p)))
        else:
            a=smooth_residues(p,(n//p**e)%p)
            if len(a)<p:masks.append((p,a))
    masks.sort(key=lambda r:len(r[1])/r[0])
    out=[]
    for s in range(1,maximum+1):
        if all(s%m in vals for m,vals in masks):
            out.append(s)
            if len(out)==count:break
    return large,out
def generate(gp,maximum,count,extend):
    code=['{tryrow(i,pr,sl) = for(j=1,#sl,my(s=sl[j],good=1,roots=List());for(k=1,#pr,my(p=pr[k],v=polrootsmod(x^6+(s-x)^6+1,p),r=select(z->z^5!=(s-z)^5,v));if(!#r,good=0;break);listput(roots,lift(r[1])));if(good,print([i,s,Vec(roots)]);return()));print([i,0,[]]);}']
    rows=load()
    prev={}
    path=HERE/"small.jsonl"
    if extend:
        prev={v[0]:v for line in path.read_text().splitlines() if (v:=json.loads(line))[1]}
    for i,(n,p,e) in enumerate(rows):
        if i in prev:continue
        large,sl=filter_rows(n,p,e,maximum,count)
        code.append(f'tryrow({i},{large},{sl});')
    r=subprocess.run([gp,'-fq','-s','128M'],input='\n'.join(code)+'\n',text=True,capture_output=True,check=True)
    assert not r.stderr,r.stderr[:2000]
    out=sorted([*prev.values(),*(json.loads(x) for x in r.stdout.splitlines())])
    assert [i for i,_,_ in out]==list(range(len(rows)))
    file=HERE/'small.jsonl'
    file.write_text(''.join(json.dumps(r)+'\n' for r in out))
    ys=[r[1] for r in out if r[1]]
    print(len(ys),'modest integral slopes;',max(ys),'largest;',sorted(ys)[len(ys)//2],'median')
    print('first examples',out[:7])
if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--gp',default='gp');parser.add_argument('--bound',type=int,default=6000);parser.add_argument('--tries',type=int,default=256)
    parser.add_argument("--extend",action="store_true");a=parser.parse_args();generate(a.gp,a.bound,a.tries,a.extend)
