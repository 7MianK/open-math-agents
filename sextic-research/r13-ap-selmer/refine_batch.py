"""Refine surviving labels using local Kummer signatures and quotient ranks."""
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import re
import subprocess
from time import sleep
from batch import GP,HERE
TOTAL=3821

def run(row):
    n,labels=row["N"],row["remaining"]
    cmd=(f'read("refine.gp"); n={n}; r=refine(n,{labels},97);'
         'print(r);\n'
         'for(m=2,3,E0=E(n,m); T=ellrankinit(E0); c=bnfcertify(T[3][1]);'
         'R=ellrank(T); print([c,R[1],R[2],R[3],elltors(E0)[1]]));\n')
    try:
        r=subprocess.run([GP,"-fq","-s","128M"],input=cmd,text=True,capture_output=True,
                         cwd=HERE,timeout=40)
        if r.returncode or r.stderr: raise RuntimeError(r.stderr)
        (cuts,live),r1,r2=map(json.loads,r.stdout.splitlines())
        assert all(a[0]==1 for a in (r1,r2))
        return dict(i=row["i"],N=n,cuts=cuts,local=live,ranks=[r1[1:],r2[1:]],
                    live=bool(live) and not any(v[2]==0 and v[-1]==1 for v in (r1,r2)))
    except Exception as e:return dict(i=row["i"],N=n,error=str(e))

def main():
    out=HERE/"refined.jsonl"
    done={json.loads(l)["i"] for l in out.read_text().splitlines()} if out.exists() else set()
    with ThreadPoolExecutor(max_workers=2) as pool,out.open("a",buffering=1) as f:
        while True:
            early={row[1] for p in [(HERE.parent/"r13-ap-cubic"/f) for f in ("first.jsonl","rest.jsonl")] for l in p.read_text().splitlines() if (row:=json.loads(l)) and row[-1]}
            rows=[json.loads(l) for l in (HERE/"census.jsonl").read_text().splitlines()]
            jobs=[r for r in rows if r.get("remaining") and r["i"] not in done]
            jobs.sort(key=lambda r:r["N"] not in early)
            if not jobs:
                if len(rows)==TOTAL:break
                sleep(2);continue
            for item in pool.map(run,jobs[:40]):
                f.write(json.dumps(item,separators=(",",":"))+"\n");done.add(item["i"])
if __name__=="__main__":main()
