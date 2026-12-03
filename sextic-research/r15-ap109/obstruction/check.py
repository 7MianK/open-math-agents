"""Run all exact row-45 obstruction and planted-point checks."""
import argparse
import ast
import os
import shutil
import subprocess
from functools import reduce
from operator import xor
from pathlib import Path

HERE=Path(__file__).resolve().parent
def scalar(mask, columns):
    return reduce(xor,(c for j,c in enumerate(columns) if (mask>>j)&1),0)

def records(gp, planted):
    env=dict(os.environ,AP45_PLANTED=str(int(planted)))
    lines=[]
    for name in ('good.gp','valuation.gp'):
        proc=subprocess.run([gp,'-fq','-s','128M',name],cwd=HERE,env=env,
                            text=True,capture_output=True,check=True)
        if proc.stderr:raise RuntimeError(proc.stderr)
        lines.extend(ast.literal_eval(row) for row in proc.stdout.splitlines())
    base=[r[1:] for r in lines if r[0]=='base']
    assert len(base)==2 and base[0]==base[1]
    data={}
    for row in lines:
        if row[0]=='good':
            p,ff,cols,labels=row[1]
            data[p]=(cols,labels)
        if row[0]=='val':
            _,p,cols,labels=row
            assert p not in data
            data[p]=(cols,labels)
    return lines,data,base[0][0]

def verify(gp):
    run=subprocess.run([gp,'-fq','reciprocity.gp'],cwd=HERE,
                       env=dict(os.environ,AP45_PLANTED='0'),text=True,capture_output=True,check=True)
    if run.stderr:raise RuntimeError(run.stderr)
    assert ast.literal_eval(run.stdout.splitlines()[-1])==['product',-1]
    print('Explicit Hilbert-symbol product -1.')
    _,data,dim=records(gp,False)
    assert dim==16
    equation=[(23,2,1),(103,3,1),(5,3,1),(3391,1,0),(740945129,3,0)]
    signature=rhs=0
    for p,project,b in equation:
        cols,labels=data[p]
        assert len(cols)==dim and labels and all((project & a).bit_count()%2==b for a in labels)
        col=sum(((project&c).bit_count()%2)<<j for j,c in enumerate(cols))
        print('required',p,'functional',col,'value',b)
        signature^=col;rhs^=b
    assert (signature,rhs)==(0,1)
    print('Contradiction for all',2**dim,'S-unit square classes.')
    lines,data,dim=records(gp,True)
    masks=[r[1] for r in lines if r[0]=='planted']
    assert len(masks)==2 and masks[0]==masks[1]
    for p,(cols,labels) in data.items():
        assert len(cols)==dim and scalar(masks[0],cols) in labels, p
    print('Planted progression (1, 4, 7) passes every one of',len(data),'local tests.')

if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('--gp',default=shutil.which('gp') or '/tmp/sextic-pari/usr/bin/gp')
    verify(arg.parse_args().gp)
