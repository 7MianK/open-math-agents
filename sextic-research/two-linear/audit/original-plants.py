"""Control the original implementation with exact integer triples."""
from pathlib import Path
from random import Random
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from search_pairs import search
rng=Random(471)
plants=[(1,1,1),(1,1,2),(63,64,65),(64,64,64),(127,127,128),
        (528,529,530),(1,2,118235),(10000,11389,11389)]
plants.extend(tuple(sorted(rng.sample(range(1,118236),3))) for _ in range(12))
rows=[(k,0,0,sum(t**6 for t in row)) for k,row in enumerate(plants)]
found={(k,a,b,c) for k,a,b,c,d in search(rows,1)['hits']}
assert all((k,*row) in found for k,row in enumerate(plants))
print('The original implementation returned all 20 planted denominator-one triples.')
