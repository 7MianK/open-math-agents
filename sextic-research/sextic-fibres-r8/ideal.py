"""Class group test on the square root of the two-summand coefficient."""
import json
import math
import subprocess
from pathlib import Path
from sympy import factorint

ROOT=Path(__file__).parent.resolve()
gp='/tmp/sextic-pari/usr/bin/gp'
rows=sum((json.loads((ROOT/name).read_text())['survivors'] for name in ('ratios-first.json','ratios-all.json')),[])
program=(ROOT/'ideal.gp').read_text()
for f,n,a,b,h in rows:
    nf={int(p):int(v) for p,v in factorint(n).items()}
    hf={int(p):int(v) for p,v in factorint(h).items()}
    if math.gcd(n,h)>1 or any(v>=6 for v in list(nf.values())+list(hf.values())):continue
    d=math.prod(p for p,e in hf.items() if e%2)
    cmd=program+'\nidealcheck('+str(d)+',['+';'.join(f'{p},{v}' for p,v in nf.items())+'])\n'
    try:
        r=subprocess.run([gp,'-fq','-s','96M'],input=cmd,text=True,capture_output=True,timeout=6)
        out=json.loads(r.stdout.strip())
    except (ValueError,subprocess.TimeoutExpired):
        print(json.dumps(dict(f=f,n=n,a=a,b=b,d=d,state='unavailable')),flush=True);continue
    print(json.dumps(dict(f=f,n=n,a=a,b=b,d=d,state='candidate' if out[-1] else 'obstructed',classes=out)),flush=True)
