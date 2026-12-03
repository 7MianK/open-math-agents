"""Sufficient obstruction to a sextic witness with four specified relative bases."""
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations_with_replacement
from math import gcd
from pathlib import Path
import argparse
import json
import subprocess

def scan(arg):
    gp,shape,seconds=arg
    k=sum(x**6 for x in shape)
    result={"shape":shape,"K":k,"curves":[],"excluded":False}
    # Given f^6-e^6=K*t^6, write F=f/t and E=e/t:
    # y^2=x^3+K at (E^2,F^3); y^2=x^3-K at (F^2,E^3).
    # Third quotient at (K*(f/e)^2,K^2*(t/e)^3).
    for coeff in (k,-k,-k**3):
        program=f'A=ellinit([0,{coeff}]); b=ellrank(A); print([b[1],b[2],elltors(A)[1]])\n'
        try:
            run=subprocess.run([gp,'-fq','-s','128M'],text=True,input=program,
                               capture_output=True,timeout=seconds)
            if run.returncode!=0 or not run.stdout.strip():
                result['curves'].append([coeff,"unavailable"]);continue
            lower,upper,torsion=json.loads(run.stdout.strip())
        except subprocess.TimeoutExpired:
            result['curves'].append([coeff,"timeout"]);continue
        result['curves'].append([coeff,lower,upper,torsion])
        if upper==0 and torsion in (1,2):
            result['excluded']=True
            break
    return result

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--gp',default='gp');ap.add_argument('--max-entry',type=int,default=9)
    ap.add_argument('--seconds',type=float,default=2);ap.add_argument('--jobs',type=int,default=2)
    ap.add_argument('--out',type=Path,required=True);a=ap.parse_args()
    shapes=[s for s in combinations_with_replacement(range(1,a.max_entry+1),4) if gcd(*s)==1]
    with ThreadPoolExecutor(max_workers=a.jobs) as ex,a.out.open('w') as fp:
        for row in ex.map(scan,((a.gp,s,a.seconds) for s in shapes)):
            print(json.dumps(row),file=fp,flush=True)
if __name__=='__main__':main()
