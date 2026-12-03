"""Ask PARI for explicit additional points on the cubic twist, never infer points from rank bounds."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
import json,subprocess,sys
from seeds import ROOT,GP
def run(row):
    k,a,b,f,s,t,c,ok=row
    code=f'k={k};s={s};t={t};c={c};f={f};\n'+'''
E=ellinit([0,16*k^2]);P=[-4*k*c/f^4,4*k*(t-s)/f^6];if(!ellisoncurve(E,P),error("P"));
R=ellrank(E,2,[P]);print([R[1],R[2],R[3],vector(#R[4],i,vector(2,j,[numerator(R[4][i][j]),denominator(R[4][i][j])]))]);
'''
    try:
        pp=subprocess.run([GP,'-fq','-s','160M'],input=code,capture_output=True,text=True,timeout=5)
        if pp.stderr:return (row,None)
        return (row,json.loads(pp.stdout))
    except subprocess.TimeoutExpired:return (row,None)
def main():
    rows=json.loads((ROOT/'seeds.json').read_text());pool=ThreadPoolExecutor(max_workers=2)
    rows=[r for r in rows if r[-1] and r[0]<2000000]
    with (ROOT/'ranks.jsonl').open('w',buffering=1) as out:
        fs=[pool.submit(run,row) for row in rows]
        for f in as_completed(fs):
            r,v=f.result();out.write(json.dumps((r,v),separators=(',',':'))+'\n')
            if v and len(v[3])>1:print(r[:4],v,flush=True)
if __name__=='__main__':main()
