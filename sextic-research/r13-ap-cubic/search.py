import os
from pathlib import Path
import json, subprocess, argparse
from collections import defaultdict
from itertools import product
from concurrent.futures import ThreadPoolExecutor, as_completed
from functools import lru_cache
from sympy import factorint
HERE=Path(__file__).resolve().parent
WORK=Path(os.environ['AP_WORK']);GP=os.environ.get('GP','gp')
ROWS=[]
for line in (HERE/'targets.tsv').read_text().splitlines():
    f,a,b,n=map(int,line.split()); ROWS.append({'FAB':[f,a,b], 'N':n})
def label(z):return tuple(z['FAB'])
def local_pass(st,entry):
    _,prime,six,ts,pole,forms=entry
    tx=[sum(a*b for a,b in zip(st,row[1]))%3 for row in forms]
    for h in range(3):
        w=[(v-h*t[0])%3 for v,t in zip(tx,forms)]
        if pole and not any(w):return True
        if any(all(rr[2][j] in (-1,k)for rr,k in zip(forms,w))for j in range(len(ts))):return True
    return False
def screen(row, save=False, ctrl=None):
    n=row['N']; C=4*n
    f='x^3+30*x^2+60*x+12'
    F=WORK/'cache'/str(n)
    if F.exists() and not ctrl:raw=json.loads(F.read_text())
    else:
        src=f'f={f};N={n};C={C};\n'+(HERE/'field.gp').read_text()+(HERE/'local.gp').read_text()+(('ctrl='+str(ctrl)+';\n'+(HERE/'control.gp').read_text()) if ctrl else '')
        p=subprocess.run([GP,'-fq','-s','120M'],input=src,text=True,capture_output=True,check=True,timeout=45)
        if p.stderr:raise ValueError(p.stderr[:500])
        raw=[json.loads(v)for v in p.stdout.splitlines()]
        if not ctrl:F.write_text(json.dumps(raw))
    _,disc,index,cyc,pp,rank=raw[0];assert (disc,index,cyc,rank)==(366228,2,[2],2)
    exs=factorint(C);blocks=[]
    for p in sorted({r[0]for r in pp}):
        places=[r for r in pp if r[0]==p]; v=exs.get(p,0)%3
        if p==2:choices=[(v,)]
        elif v:choices=[tuple(v*int(i==j)for i in range(len(places)))for j,r in enumerate(places)if r[2]==1]
        else:choices=[(0,)*len(places)]
        blocks.append(choices)
    st=[sum(t,())+u for t in product(*blocks)for u in product(range(3),repeat=rank)]
    first=len(st)
    for _,ix,mat in (v for v in raw if v[0]=='support'):
        st=[s for s in st if not s[ix-1] or any(all((sum(e*w for e,w in zip(s,vec))-h*g-r)%3==0 for g,r,vec in mat)for h in range(3))]
    actual=None
    if ctrl:
        _,v,tt=raw[-1]
        uu=[(a,b)for a,b in product(range(3),repeat=2) if all((a*c+b*d-t)%3==0 for c,d,t in tt)]
        assert len(uu)==1
        actual=tuple(v)+uu[0]
    res=[]
    for specific in (0,1):
        states=st
        if specific:states=[s for s in states if all(not e or p==2 or not root or root==-1 or pow(2*root,(p-1)//2,p)!=p-1 for e,(p,_,deg,root)in zip(s,pp))]
        for _,mat,plane,sextic in (v for v in raw if v[0]=='three'):
            want=set(map(tuple,sextic if specific else plane));cols=list(zip(*mat))
            states=[s for s in states if tuple(sum(e*t for e,t in zip(s,col))%3 for col in cols)in want]
        for ent in (v for v in raw if v[0]=='good'and v[2]==specific):
            states=[s for s in states if local_pass(s,ent)]
        if ctrl:assert actual in states, (ctrl,specific,actual,len(states))
        res.append(len(states))
    return [label(row),n,first,len(st),*res]
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--lo',type=int,default=0);ap.add_argument('--hi',type=int,default=40);ap.add_argument('--jobs',type=int,default=3);a=ap.parse_args()
    (WORK/'cache').mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=a.jobs)as pool:
        tasks={pool.submit(screen,row):row for row in ROWS[a.lo:a.hi]}
        for task in as_completed(tasks):
            try: print(json.dumps(task.result()),flush=True)
            except Exception as e:print(json.dumps([label(tasks[task]),'failed',str(e)[:500]]),flush=True)
