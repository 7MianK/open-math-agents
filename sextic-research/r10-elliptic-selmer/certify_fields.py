"""Certify the actual defining bnfs used by the two Selmer computations."""
import json
import subprocess
import argparse
from concurrent.futures import ThreadPoolExecutor,as_completed

from sieve import ROOT,GP,models
from batch import jobs
from family import seeds

def certify(job,timeout=180):
    a,b,i=job;n=seeds[i][0]
    # Both actual PARI structures are certified, even when their orders are isomorphic.
    rows=[]
    for a2,a4,a6 in models(a,b,n):
        gp=f'E=ellinit([0,{a2},0,{a4},{a6}]);T=ellrankinit(E);print(vector(#T[3],i,[T[3][i].disc,Vecrev(T[3][i].pol),T[3][i].no,bnfcertify(T[3][i])]));\n'
        proc=subprocess.run([GP,'-fq','-s','192M'],input=gp,text=True,capture_output=True,timeout=timeout)
        assert not proc.stderr and proc.returncode==0,proc.stderr
        row=json.loads(proc.stdout);assert all(ok==1 for D,f,h,ok in row);rows.append(row)
    path=ROOT/f'fields-{a}-{b}-{i}.json'
    path.write_text(json.dumps(rows,separators=(',',':'))+'\n')
    return job,'certified',[(line[0][0],line[0][2]) for line in rows]
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('height',nargs='?',type=int,default=15);ap.add_argument('--timeout',type=int,default=180);ap.add_argument('--job',nargs=3,type=int);opt=ap.parse_args()
    targets=[tuple(opt.job)] if opt.job else jobs(opt.height)
    with ThreadPoolExecutor(max_workers=2) as ex:
        futures={ex.submit(certify,job,opt.timeout or None):job for job in targets if not (ROOT/f'fields-{job[0]}-{job[1]}-{job[2]}.json').exists()}
        for fut in as_completed(futures):
            try:print(fut.result(),flush=True)
            except Exception as e:print(futures[fut],repr(e),flush=True)
