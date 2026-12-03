"""Replay the AP class census, controls, local-solubility and height certificates."""
import argparse
import os
import subprocess
import sys
from pathlib import Path
from tempfile import gettempdir
from concurrent.futures import ThreadPoolExecutor
from math import gcd
import json

p=argparse.ArgumentParser()
p.add_argument('--gp',default='gp')
p.add_argument('--jobs',type=int,default=4)
p.add_argument('--work',default=str(Path(gettempdir())/'ap-sextic-verification'))
p.add_argument('stage',nargs='?',default='all',choices=['all','local','classes','controls','height','cover'])
a=p.parse_args()
os.environ['AP_WORK']=str(Path(a.work).resolve());os.environ['GP']=a.gp
import search, sixth, masks, lattice, cover
from sympy import integer_nthroot
H=Path(__file__).resolve().parent;W=Path(a.work).resolve();W.mkdir(exist_ok=True,parents=True)
(W/'cache').mkdir(exist_ok=True);(W/'sixth-cache').mkdir(exist_ok=True)
def child(name,capture=False):
    return subprocess.run([sys.executable,str(H/name)],cwd=H,check=True,text=True,capture_output=capture)
for row in search.ROWS:
    f,A,B=row['FAB'];n=row['N']
    assert f>A and f>B and gcd(gcd(f,A),B)==1
    d=f**6-A**6-B**6
    k=21**6*n
    assert d%k==0 and integer_nthroot(d//k,6)[1]
if a.stage in ('all','local'):
    child('els.py')
    assert json.loads((W/'excluded-place.json').read_text())==[]
if a.stage in ('all','classes'):
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:
        first=list(pool.map(search.screen,search.ROWS))
        selected=[i for i,v in enumerate(first)if v[-1]]
        assert len(first)==3821 and sum(bool(v[-2])for v in first)==2077 and len(selected)==636
        def runone(i):return sixth.six(search.ROWS[i])
        second=list(pool.map(runone,selected))
        selected=[i for i,v in zip(selected,second)if v[-1]]
        assert len(selected)==27
        third=list(pool.map(lambda i:sixth.six(search.ROWS[i],limit=307),selected))
        final=[i for i,v in zip(selected,third)if v[-1]]
        assert final==[45,1446,2893,3130],final
        print('3821 source twists, 2077 survive plane descent, 636 survive square-coordinate cube classes, 27 survive sixth classes through 101, four through 307',final)
if a.stage in ('all','controls'):
    child('test.py');child('testsix.py')
if a.stage in ('all','cover'):
    cover.check()
    job=subprocess.run([a.gp,'-fq'],input=(H/'special.gp').read_text(),text=True,capture_output=True,check=True)
    assert not job.stderr and 'passed' in job.stdout,job.stderr
    print(job.stdout.strip())
if a.stage in ('all','height'):
    data=masks.directions(45); (W/'masks-45.json').write_text(json.dumps(data))
    lattice.build()
    binpath=W/'height-check'
    subprocess.run(['g++','-O3','-std=c++17',str(H/'lattice.cc'),'-lgmpxx','-lgmp','-o',str(binpath)],check=True)
    for typ in ['control','input']:
        with (W/('height-'+typ+'.txt')).open()as fp:
            job=subprocess.run([str(binpath)],stdin=fp,text=True,capture_output=True,check=True)
        expected=(H/('height-control.log'if typ=='control'else 'height.log')).read_text()
        assert job.stdout==expected,job.stdout
        print(job.stdout.strip())
