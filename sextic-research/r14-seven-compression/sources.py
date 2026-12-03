"""Fetch or read the public identities without redistributing the source collection."""
import csv,json,re,sys,subprocess,hashlib
from pathlib import Path
from math import gcd
root=Path(__file__).resolve().parent
URL='https://powersums.jorisperrenet.com/export.csv?category=6-1-7-coprime-7&sort=highest'
def data(fp):
    for row in csv.DictReader(fp.read_text().splitlines()):
        def terms(s):
            return [int(a) for k,a in re.findall(r'(?:(\d+)·)?(\d+)\^6',s) for _ in range(int(k or 1))]
        left,right=row['Identity'].split('=')
        F,=terms(left);a=tuple(sorted(terms(right)))
        assert len(a)==7 and F%7 and gcd(F,*a)==1 and sum(i**6 for i in a)==F**6
        yield F,a
if __name__=='__main__':
    fp=Path(sys.argv[1]);subprocess.run(["curl","-fsSL",URL,"-o",str(fp)],check=True);rows=list(data(fp))
    print('rows',len(rows),'max RHS',max(f for f,a in rows),'sha256',hashlib.sha256(fp.read_bytes()).hexdigest())
