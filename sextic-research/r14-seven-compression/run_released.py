from pathlib import Path
from math import prod
from sympy import factorint
import subprocess,sys
root=Path(__file__).resolve().parent
tab=root.parent/'shape-64'/'tables.txt'
def run(inp):
    p=subprocess.run(['/tmp/r14-released',str(tab)],input=inp,text=True,capture_output=True,check=True);return p.stdout
def control():
    for f,e in [(2,1),(4,3),(17,8),(1003,251),(1002,731),(5153,773)]:
        n=f**6-e**6;fs=factorint(n);s=f'{n} {len(fs)} '+' '.join(f'{p} {v}' for p,v in fs.items())+'\n'
        out=list(map(int,run(s).split()));assert out[3]>0
        h=[f-e,f+e,f*f+f*e+e*e,f*f-f*e+e*e]
        row=[prod(p**(v%6) for p,v in factorint(z).items()) for z in h]
        assert row in [out[j:j+4] for j in range(4,len(out),4)],(f,e)
    print('planted',6,flush=True)
if __name__=='__main__':
    control()
    total=0;raw=0;surv=0;cnt=0;pos=0;live=[]
    dest=root/'reverse-sieve';dest.mkdir(exist_ok=True)
    for p in sorted((root/'factor-chunks').glob('*.txt')):
        out=dest/p.name
        if not out.exists():
            q=out.with_suffix('.tmp');q.write_text(run(p.read_text()));q.replace(out)
        for ln in out.read_text().splitlines():
            n,a,b,c,*r=map(int,ln.split());total+=1;raw+=a;surv+=b;cnt+=c;pos+=bool(b)
            if c:live.append((n,c))
    print('tested',total,'coefficient allocations',raw,'after modular tests',surv,'in shapes',pos,'after elliptic square test',cnt,'in shapes',len(live),live[:18],flush=True)
