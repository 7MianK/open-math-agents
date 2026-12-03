import json,sys,subprocess,time
from concurrent.futures import ThreadPoolExecutor
from field_data import ROOT,GP
def run(item):
    i,n,k,m,h=item
    src=(ROOT/'coverings.gp').read_text()+f'print(coverpts({k},{m},{h}));\n'
    try:t=time.monotonic();p=subprocess.run([GP,'-fq','-s','128M'],input=src,text=True,capture_output=True,timeout=30)
    except subprocess.TimeoutExpired:return [i,k,m,h,'timeout']
    if p.stderr:return [i,k,m,h,'error',p.stderr[:100]]
    return [i,k,m,h,json.loads(p.stdout),round(time.monotonic()-t,2)]
def main(N,H):
    data=json.loads((ROOT/'fields.json').read_text())['rows']
    ids=sorted(range(3821),key=lambda i:data[i][1])[:N]+list(range(3821,len(data)))
    items=[(i,data[i][0],data[i][1],m,H) for i in ids for m in (2,3)]
    with ThreadPoolExecutor(2) as ex,(ROOT/'covers.jsonl').open('w') as o:
        for r in ex.map(run,items):
            print(json.dumps(r,separators=(',',':')),file=o,flush=True)
            if isinstance(r[4],list) and r[4][4]:print(r[0],r[2],'points',len(r[4][4]),r[5],flush=True)
if __name__=='__main__':main(*map(int,sys.argv[1:]))
