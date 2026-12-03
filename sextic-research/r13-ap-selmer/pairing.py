"""Match the full Selmer basis to PARI's Cassels pairing before using its radical."""
from concurrent.futures import ThreadPoolExecutor
import json
import subprocess
from batch import HERE,GP

def calc(n,m):
    prefix='G=groupclasses(n,2,rr);' if m==3 else 'setrand(startstate);'
    code=(f'read("filter.gp");n={n};m={m};{prefix}'
          'T=ellrankinit(E(n,m));cf=bnfcertify(T[3][1]);st=getrand();C=ell2cover(T);'
          'print(vector(#C,i,Str(C[i][1])));setrand(st);setdebug("ellrank",2);'
          'R=ellrank(T);print([cf,R[1],R[2],R[3],#R[4]]);\n')
    r=subprocess.run([GP,'-fq','-s','128M'],cwd=HERE,input=code,text=True,capture_output=True,timeout=40)
    r.check_returncode()
    orig,rank=map(json.loads,r.stdout.splitlines());assert rank[0]==1
    observed=[v.split('Y^2 = ')[1].strip() for v in r.stderr.splitlines() if 'reduced quartic: Y^2 = 'in v]
    pairing=[v.split('Cassels Pairing: ')[1].strip() for v in r.stderr.splitlines() if 'Cassels Pairing: 'in v]
    if not orig or rank[3]==0 or len(pairing)!=1 or orig!=observed[:len(orig)] or len(set(orig))!=len(orig):
        return dict(m=m,rank=rank,matched=False)
    rows=pairing[0].strip('[]').split(';')
    mat=[[int(e) for e in z.split(',')] for z in rows]; d=len(orig)
    assert len(mat)==d and all(len(z)==d for z in mat)
    assert all(mat[i][j]==mat[j][i] and (i!=j or mat[i][i]==0) for i in range(d) for j in range(d))
    radical=[x for x in range(2**d) if all(sum(e*((x>>j)&1) for j,e in enumerate(z))%2==0 for z in mat)]
    assert len(radical)==2**(d-rank[3])
    return dict(m=m,rank=rank,matched=True,quartics=orig,matrix=mat,radical=radical)
def run(row):
    n,s=row['N'],row['local']
    p=subprocess.run([GP,'-fq','-s','128M'],cwd=HERE,text=True,input=f'read("wild.gp");print(wild({n},{s}));\n',capture_output=True,timeout=40)
    assert not p.stderr,p.stderr
    cuts,s=json.loads(p.stdout)
    checks=[]
    for m in (2,3):
        if s and row['ranks'][m-2][2]:
            data=calc(n,m);checks.append(data)
            if data['matched']:
                s=[a for a in s if a[m-2] in data['radical']]
    return dict(i=row['i'],N=n,wild=cuts,pairings=checks,remaining=s)
def main():
    rows=[r for l in (HERE/'refined.jsonl').read_text().splitlines() if(r:=json.loads(l)).get('live')]
    out=HERE/'final.jsonl';done={json.loads(l)['i'] for l in out.read_text().splitlines()} if out.exists() else set()
    with ThreadPoolExecutor(max_workers=2) as pool,out.open('a',buffering=1) as f:
        for q in pool.map(run,[r for r in rows if r['i'] not in done]):
            f.write(json.dumps(q,separators=(',',':'))+'\n')
if __name__=='__main__':main()
