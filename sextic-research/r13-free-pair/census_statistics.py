"""Summarize the generated certificates without counting the four planted rows."""
import json
from collections import Counter
from math import prod
from pathlib import Path

ROOT=Path(__file__).resolve().parent

def rows(name):
    with (ROOT/name).open() as stream:
        for line in stream: yield json.loads(line)

def summarize(labels, count_names):
    counts=Counter()
    twists=set()
    for name in count_names:
        for line in (ROOT/f'counts-{name}.txt').read_text().splitlines():
            _,start,after=map(int,line.split())
            counts['primitive triples']+=start
            counts['small prime survivors']+=after
    counts['unresolved']=0
    for name in labels:
        for row in rows(f'descent-{name}.jsonl'):
            if row['target'][0]<0 or 'classes' not in row:continue
            counts['everywhere locally soluble rows']+=1
            n=prod(p**(e%6) for p,e in row['fac'])
            twists.add(n)
            if n in (1,2): counts['exceptional rows']+=1
            if any(w is None for _,_,w in row['classes']):counts['Gaussian survivors']+=1
        for target,assignments in rows(f'factor-split-{name}.jsonl'):
            if target[0]<0:continue
            keep=sum(w is None for _,_,w in assignments)
            if keep:counts['factor split survivors']+=1;counts['factor split assignments']+=keep
        for target,assignments in rows(f'joint-{name}.jsonl') if (ROOT/f'joint-{name}.jsonl').exists() else []:
            if target[0]<0:continue
            if any(any(r is None for _,_,r in g) and any(r is None for _,_,r in e) for a,b,g,e in assignments):
                counts['unresolved']+=1
    counts['distinct locally soluble sixth-free coefficients']=len(twists)
    assert counts['unresolved']==0 and counts['exceptional rows']==0
    return dict(counts)
if __name__=='__main__':
    print(json.dumps({'full-65000':summarize(['20k','65k'],['20k','65k']),'any-3000':summarize([f'A{i}' for i in range(200,3001,200)],['all3k'])},indent=2))
