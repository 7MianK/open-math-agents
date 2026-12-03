"""Rebuild the global denominator proof, finite search, and independent audit."""
from pathlib import Path
import subprocess,sys,json,tempfile
from uniform import ROOT
def main():
    H=100000;prefix=1250000
    subprocess.run([sys.executable,'uniform.py',str(H)],cwd=ROOT,check=True)
    rows=json.loads((ROOT/f'uniform-{H}.json').read_text())
    with tempfile.TemporaryDirectory() as td:
        exe=Path(td)/'window'
        subprocess.run(['g++','-O3','-std=c++17','-Wall','-Wextra','window.cpp','-lgmpxx','-lgmp','-o',str(exe)],cwd=ROOT,check=True)
        for r in rows:
            q=r['q'];extra=Path(td)/str(q)
            extra.write_text(''.join(f'{f} {a} {g}\n' for f,a,n,g,z in r['upper_convergents']))
            proc=subprocess.run([str(exe),str(q),str(H),str(prefix),str(r['nonconvergent_A_bound']),str(extra)],text=True,capture_output=True,check=True)
            assert not proc.stderr and 'HIT' not in proc.stdout
            (ROOT/f'window{q}.txt').write_text(proc.stdout)
    res=subprocess.run([sys.executable,'audit.py'],cwd=ROOT,text=True,capture_output=True,check=True)
    assert not res.stderr
    (ROOT/'audit.json').write_text(res.stdout)
if __name__=='__main__':main()
