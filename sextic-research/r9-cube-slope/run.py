"""Feed group operations and exact lift tests to PARI without writing large coordinates."""
import argparse,json,math,subprocess,sys
from pathlib import Path
ROOT=Path(__file__).parent.resolve()

def source():
    seeds=[]
    for line in (ROOT.parent/'ternary-brauer-r8'/'factors.jsonl').read_text().splitlines():
        n,ps,es=json.loads(line)
        assert n==math.prod(p**e for p,e in zip(ps,es))
        g=math.prod(p**(e//6) for p,e in zip(ps,es))
        seeds.append((n//g**6,g))
    return seeds

def points(pts):
    return '['+','.join('['+','.join(str(n)+'/'+str(d) for n,d in P)+']' for P in pts)+']'

def gp_job(j):
    return '['+','.join([str(j['d']),points(j['points']),str(j['box']),str(j['tors']),str(j['scales'])])+']'

def run(jobs,seeds,gp):
    cmds=(ROOT/'group.gp').read_text()+'\nNs='+str([k for k,g in seeds])+';init_masks();\n'
    for i,j in enumerate(jobs):
        cmds+=f'print([{i},runjob({gp_job(j)})]);\n'
    proc=subprocess.Popen([gp,'-fq','-s','192M'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
    out,err=proc.communicate(cmds)
    if proc.returncode or err:raise RuntimeError(err[:2000])
    rows=[json.loads(line) for line in out.strip().splitlines()]
    assert len(rows)==len(jobs),out[:1000]
    return [dict(tag=jobs[i]['tag'],name=jobs[i]['name'],stats=ret[0],example=ret[1],hits=ret[2]) for i,ret in rows]

if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--gp',default='gp');a.add_argument('--test',action='store_true');a.add_argument('--tag');args=a.parse_args()
    jobs=json.loads((ROOT/'jobs.json').read_text())
    if args.test:
        jobs=[j for j in jobs if j['tag']=='catalogue' and j['d'] in (1,2,19)]
        for j in jobs:j['box']=[2]*len(j['box'])
    if args.tag:jobs=[j for j in jobs if j['tag']==args.tag]
    for row in run(jobs,source(),args.gp):print(json.dumps(row,separators=(',',':')))
