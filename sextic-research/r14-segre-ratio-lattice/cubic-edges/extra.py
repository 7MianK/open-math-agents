"""Find actual extra rational Mordell points on ordinary sum-of-two-cubes quotient fibres."""
from pathlib import Path
from math import gcd,prod
from fractions import Fraction as Q
from concurrent.futures import ThreadPoolExecutor
import subprocess,json,sys
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent))
from build import GP,factors
from inverse import edges
def scan():
    es={(a,b) for b in range(2,80) for a in range(1,b) if gcd(a,b)==1}
    es.update((a,b) for s,a,b,d,g in edges(120))
    vals={a**6+b**6 for a,b in es};ff=factors(vals);rows=[]
    for a,b in es:
        S=a**6+b**6;c=prod(p**(e//3) for p,e in ff[S].items());k=S//c**3
        rows.append((k,a,b,c))
    rows.sort()
    def one(row):
        k,a,b,c=row
        # The coefficient of y^2 = x^3 - 432 k^2 is an exact sixth-power rescaling.
        cmd=f'E=ellinit([0,-432*{k}^2]); r=ellrank(E,2);v=r[4];print(apply(P->[numerator(P[1]),denominator(P[1]),numerator(P[2]),denominator(P[2])],v));\n'
        try:
            z=subprocess.run([GP,'-fq','-s','150M'],input=cmd,text=True,capture_output=True,timeout=3,check=True)
            if not z.stderr:return row,json.loads(z.stdout)
        except (subprocess.SubprocessError,ValueError):pass
        return row,None
    with ThreadPoolExecutor(max_workers=2) as ex:
        with (ROOT/'ranks.jsonl').open('w',buffering=1) as out:
            for row,points in ex.map(one,rows[:120]):out.write(json.dumps([row,points],separators=(',',':'))+'\n')
if __name__=='__main__':scan()
