from collections import Counter
from pathlib import Path
from sympy import primerange
from slopes import locally
import sys
infile,outfile=sys.argv[1:]
data=[tuple(map(int,row.split())) for row in Path(infile).read_text().splitlines()]
mods=[(2,256),(3,243),(7,343),(11,121),(13,169),(19,361),(5,125),(17,289)]
mods.extend((p,p) for p in primerange(5,255))
for p,q in mods:
    data=[(f,c) for f,c in data if locally(f,c,p,q)]
    print(p,q,len(data),flush=True)
    if not data:break
Path(outfile).write_text(''.join(f'{f} {c}\n' for f,c in data))
