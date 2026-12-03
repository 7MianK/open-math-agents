import ast
from functools import reduce
from operator import xor
from pathlib import Path
from itertools import product
rows=Path('second-good.txt').read_text().splitlines()
rows=[ast.literal_eval(line) for line in rows if line.startswith('["base"')or line.startswith('["good"')]
_,dim,gauge=rows[0]
span={0}
for b in gauge:span|={x^b for x in span}
rem=set(range(2**dim))
keep=[]
while rem:
    a=min(rem);keep.append(a);rem.difference_update(a^v for v in span)
print(dim,len(span),len(keep))
for tag,(p,ff,sg,allow) in rows[1:]:
    if len(allow)==2**len(ff):continue
    keep=[a for a in keep if reduce(xor,(s for i,s in enumerate(sg)if a>>i&1),0)in allow]
    print(p,len(keep))
for line in Path('second-val.txt').read_text().splitlines():
    if not line.startswith('["val"'):continue
    _,p,sg,allow=ast.literal_eval(line)
    keep=[a for a in keep if reduce(xor,(s for i,s in enumerate(sg)if a>>i&1),0)in allow]
    print('val',p,len(keep))
print(keep)
