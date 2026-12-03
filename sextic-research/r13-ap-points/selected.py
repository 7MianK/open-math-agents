from field_data import ROOT,GP
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys,subprocess,json
def run(item):
    i,n,m,lab,h=item
    src=(ROOT/'conic.gp').read_text()+f'w=classquartic({n},{m},{lab},{h});v=w[4];print([w[1],w[2],Vec(Vecrev(v[1])),Vec(Vecrev(v[2])),w[5]]);\n'
    try:p=subprocess.run([GP,'-fq','-s','256M'],input=src,text=True,capture_output=True,timeout=50)
    except subprocess.TimeoutExpired:return [i,n,m,lab,h,'timeout']
    if p.stderr:return [i,n,m,lab,h,'error',p.stderr[:500]]
    return [i,n,m,lab,h,json.loads(p.stdout)]
def main(h):
    data=json.loads((ROOT/'fields.json').read_text())['rows'];rs=[]
    selected={45:[[1,2]],218:[[2,1],[4,2]],3821:[[2,1],[2,3]]}
    f=sys.argv[2] if len(sys.argv)>2 else None
    if f:selected={int(k):v for k,v in json.loads(Path(f).read_text()).items()};selected[3821]=[[2,1],[2,3]]
    for i,pairs in selected.items():
        n=data[i][0]
        for m in (2,3):
            for label in sorted({row[m-2] for row in pairs}):rs.append([i,n,m,label,h])
    with ThreadPoolExecutor(2) as ex,(ROOT/f'conic-{h}.jsonl').open('w') as o:
        for x in ex.map(run,rs):
            print(json.dumps(x,separators=(',',':')),file=o,flush=True)
            print(x[:5],x[5] if isinstance(x[5],str) else len(x[5][1]),flush=True)
if __name__=='__main__':main(int(sys.argv[1]))
