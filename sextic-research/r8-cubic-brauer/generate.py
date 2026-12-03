"""Construct explicit residue points for the joint cubic and quaternion classes."""
import argparse
import json
from pathlib import Path
import subprocess

ROOT=Path(__file__).parent.resolve()
PREVIOUS=ROOT.parent/'ternary-brauer-r8'

def load(name):
    return [json.loads(line) for line in (PREVIOUS/name).read_text().splitlines()]

if __name__=='__main__':
    par=argparse.ArgumentParser();par.add_argument('--gp',default='gp');args=par.parse_args()
    commands=(ROOT/'local.gp').read_text()
    for (n,ps,es),(N,prior,_) in zip(load('factors.jsonl'),load('masks.jsonl')):
        assert n==N
        pp=[(p,e) for p,e in zip(ps,es) if p>3 and e%2 and e%3]
        order=sorted(pp,key=lambda pair:(pair[0]!=prior,-pair[0]))
        candidates=','.join(f'[{p},{e}]' for p,e in order)
        commands+=f'\nP=[{candidates}];for(i=1,#P,p=P[i][1];e=P[i][2];v=cubic_masks(p,e,2000);if(#v,print([{n},p,e,v]);break));\n'
    done=subprocess.run([args.gp,'-fq','-s','128M'],input=commands,text=True,capture_output=True,check=True)
    assert not done.stderr,done.stderr
    print(done.stdout,end='')
