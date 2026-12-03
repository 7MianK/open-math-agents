from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from math import gcd,prod
from itertools import combinations
import sys,json,shutil
from sources import data
from descend import descent,here
gp=shutil.which('gp') or '/tmp/sextic-pari/usr/bin/gp'
def run(job):
    path,ns=job
    if path.exists():return
    result=descent.factors(gp,ns)
    pr={p for n,fs in result.items() for p,e in fs}
    descent.certify_primes(gp,pr)
    for k,fs in result.items():assert k==prod(p**e for p,e in fs)
    tmp=path.with_suffix('.tmp');tmp.write_text(''.join(f'{k} '+str(len(fs))+' '+' '.join(str(a) for v in fs for a in v)+'\n' for k,fs in result.items()));tmp.replace(path)
if __name__=='__main__':
    f=Path(sys.argv[1]);keys=[]
    for h,bases in data(f):
        for group in combinations(bases,4):
            g=gcd(*group);a=[x//g for x in group]
            keys.append((max(a),sum(x**6 for x in a)))
    vals=[k for height,k in sorted(keys)]
    sub=here/'factor-chunks';sub.mkdir(exist_ok=True)
    jobs=[(sub/f'{i:05}.txt',vals[i:i+250]) for i in range(0,len(vals),250)]
    with ThreadPoolExecutor(4) as pool:
        for _ in pool.map(run,jobs):pass
    print('all factorizations prime-certified',len(vals))
