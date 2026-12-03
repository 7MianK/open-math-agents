"""Factor every residual using PARI and certify every reported prime."""
import argparse,json,subprocess,tempfile
from math import prod
from pathlib import Path


def certified(gp, numbers):
    with tempfile.TemporaryFile(mode='w+t') as program:
        program.write('one(n)={my(f=factor(n));for(i=1,matsize(f)[1],if(!isprime(f[i,1]),error("factor primality")));print([n,Vec(f[,1]),Vec(f[,2])]);};\n')
        for n in numbers:program.write(f'one({n});\n')
        program.seek(0)
        with subprocess.Popen([gp,'-fq','-s','128M'],stdin=program,stdout=subprocess.PIPE,text=True) as run:
            assert run.stdout is not None
            for line,n in zip(run.stdout,numbers,strict=True):
                m,ps,es=json.loads(line);f=list(zip(ps,es,strict=True));assert m==n and prod(p**e for p,e in f)==n
                yield n,f
            assert run.wait()==0


def main():
    args=argparse.ArgumentParser(description=__doc__);args.add_argument('gp');args.add_argument('source',type=Path);args.add_argument('output',type=Path);q=args.parse_args()
    rows=[list(map(int,l.split())) for l in q.source.read_text().splitlines()]
    ns=sorted({r[-1] for r in rows},key=lambda n:(n.bit_length(),n));seen=set()
    if q.output.exists():
        for line in q.output.read_text().splitlines():
            n,fs=json.loads(line);assert prod(p**e for p,e in fs)==n and n not in seen;seen.add(n)
    todo=[n for n in ns if n not in seen]
    with q.output.open('a',buffering=1) as out:
        for n,fs in certified(q.gp,todo):out.write(json.dumps([n,fs],separators=(',',':'))+'\n')
    print('certified factorizations',len(ns),flush=True)


if __name__=='__main__':main()
