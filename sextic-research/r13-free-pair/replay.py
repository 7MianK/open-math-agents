"""Rebuild the two complete free-pair censuses, including their controls."""
import argparse,json,subprocess,sys
from pathlib import Path
from tempfile import TemporaryDirectory

root=Path(__file__).resolve().parent
a=argparse.ArgumentParser();a.add_argument('--gp',default='gp');args=a.parse_args()
def run(cmd,stdout=None,stderr=None):
    subprocess.run(cmd,cwd=root,stdout=stdout,stderr=stderr,check=True)
with TemporaryDirectory() as tmp:
    exe=str(Path(tmp)/'enumerate')
    run(['g++','-O3','-std=c++17','targets.cpp','-o',exe])
    for name,argv in [('20k',['1','20000']),('65k',['20001','65000']),('all3k',['1','3000','all'])]:
        with (root/f'targets-{name}.txt').open('w') as out,(root/f'counts-{name}.txt').open('w') as err:
            run([exe,*argv],out,err)
    from contextlib import ExitStack
    with ExitStack() as stack:
        parts={h:stack.enter_context((root/f'targets-A{h}.txt').open('w')) for h in range(200,3001,200)}
        with (root/'targets-all3k.txt').open() as lines:
            for line in lines:
                f=int(line.split(maxsplit=1)[0]);parts[((f+199)//200)*200].write(line)
    for name in ['20k','65k',*(f'A{h}' for h in range(200,3001,200))]:
        for prog,extra in [('descent',['--gp',args.gp]),('split',[]),('joint',[])]:
            run([sys.executable,prog+'.py',name,*extra])
    run([sys.executable,'controls.py'])
    out=subprocess.check_output([sys.executable,'census_statistics.py'],cwd=root,text=True)
    assert json.loads(out)==json.loads((root/'statistics.json').read_text())
    print(out)
