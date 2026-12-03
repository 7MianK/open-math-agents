"""Canonicalize freely permutable base labels and compare every resulting line."""
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse,hashlib,subprocess,os

def canonical(source,target):
    n=0
    with source.open() as reader,target.open('w') as writer:
        for line in reader:
            f,a,b,c,nr=map(int,line.split())
            a,b,c=sorted((a,b,c))
            writer.write(f'{f} {a} {b} {c} {nr}\n')
            n+=1
    env={**os.environ,'LC_ALL':'C'}
    subprocess.run(['sort','--parallel=1','-o',str(target),str(target)],env=env,check=True)
    return n
def summarize(source,independent):
    with TemporaryDirectory() as temp:
        p,q=(Path(temp)/k for k in ('old','new'))
        n=canonical(source,p);m=canonical(independent,q)
        subprocess.run(['cmp',str(p),str(q)],check=True)
        with p.open('rb') as fp:h=hashlib.file_digest(fp,'sha256').hexdigest()
        assert n==m
        print(source.name,n,h,'byte-for-byte identical')
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('reference',type=Path)
    parser.add_argument('direct',type=Path)
    args=parser.parse_args()
    summarize(args.reference,args.direct)
