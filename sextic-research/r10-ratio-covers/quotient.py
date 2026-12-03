"""Rank on the small-cubic-field, N-quadratically-twisted Mordell quotients."""
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path
import sys,json,subprocess
HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'r9-free-ratio-descent'
GP='/tmp/sextic-pari/usr/bin/gp'
def check(row,j,budget):
    f,u,v=row
    r=json.loads((OLD/f'case-{f}-{u}-{v}.json').read_text());H,N=r['H'],r['N']
    K=H**j*N**3
    cmd=f'E=ellinit([0,{K}]);M=ellminimalmodel(E);r=ellrank(M,0);print([r[1],r[2],r[3],#r[4],elltors(M)[1]]);\nquit\n'
    try:
        res=subprocess.run([GP,'-fq','-s','192M'],input=cmd,capture_output=True,text=True,timeout=budget)
        assert res.returncode==0 and not res.stderr,res.stderr
        out=json.loads(res.stdout)
    except (subprocess.TimeoutExpired, Exception) as ex:out=str(ex)[:190]
    return [f,u,v,j,out]
if __name__=='__main__':
    pairs=sorted({tuple(row[:3]) for row in json.loads((HERE/'local-good.json').read_text())},key=lambda v:(v[1]**6+v[2]**6))
    with ThreadPoolExecutor(max_workers=3) as pool:
        todo=[pool.submit(check,row,j,100) for row in pairs for j in [1,2]]
        for future in as_completed(todo):
            print(json.dumps(future.result()),flush=True)
