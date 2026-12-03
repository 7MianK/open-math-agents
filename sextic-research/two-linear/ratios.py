import argparse
import itertools
import json
import math
import subprocess
from pathlib import Path
from sympy import factorint

ROOT=Path(__file__).parent

def evaluate(gp,shape):
    h=2*sum(i**6 for i in shape)
    d=math.prod(int(p) for p,v in factorint(h).items() if v%2)
    program=(ROOT/'ratio-curves.gp').read_text()+f'\nprint([check({d},-18,48,1),check({d},78,1488,2)])\n'
    try:
        p=subprocess.run([gp,'-fq','-s','64M'],input=program,text=True,capture_output=True,timeout=8)
        curves=json.loads(p.stdout.strip())
    except (ValueError,subprocess.TimeoutExpired):curves=None
    return dict(shape=shape,d=d,curves=curves,
                excluded=bool(curves and any(r[1]==0 and r[3]==0 for r in curves)))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--gp',default='gp');p.add_argument('--bound',type=int,default=8)
    args=p.parse_args()
    for shp in itertools.combinations_with_replacement(range(1,args.bound+1),3):
        if math.gcd(*shp)==1:print(json.dumps(evaluate(args.gp,shp)),flush=True)
