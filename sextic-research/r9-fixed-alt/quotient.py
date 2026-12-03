from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from shutil import which
import json,subprocess,time
HERE=Path(__file__).resolve().parent
GP=which('gp') or '/tmp/sextic-pari/usr/bin/gp'
seeds=[json.loads(r)[0] for r in (HERE.parent/'ternary-brauer-r8'/'factors.jsonl').read_text().splitlines()]
a,b=132,103
q=a**6+32*b**6
def compute(spec):
    idx,recip=spec
    C=32*seeds[idx]
    if not recip:
        E=[0,15*a*a*C,0,15*a**4*C*C,q*C**3]
    else:
        E=[0,15*a**4*C,0,15*a*a*q*C*C,q*q*C**3]
    cmd=f'E=ellminimalmodel(ellinit({E}));print(elltors(E));print(ellrootno(E));print(ellrank(E));\n'
    try:
        r=subprocess.run([GP,'-fq','-s','400M'],input=cmd,text=True,capture_output=True,timeout=70)
        return [idx,recip,r.stdout.strip().splitlines(),r.stderr[:220]]
    except subprocess.TimeoutExpired as e:return [idx,recip,(e.stdout or b'').decode().strip().splitlines(),'timeout']
with ThreadPoolExecutor(max_workers=2) as pool:
    for row in pool.map(compute,[(i,j) for i in (71,193) for j in (0,1)]):print(json.dumps(row),flush=True)
