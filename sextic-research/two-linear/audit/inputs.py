"""Emit the census and planted positive controls for the independent C++ audit."""
from pathlib import Path
import json,random
ROOT=Path(__file__).resolve().parents[1]
rows=json.loads((ROOT/'five-million.json').read_text())['rows']
for f,a,b,n in rows:print(n,0,0,0)
rng=random.Random(471)
plants=[(1,1,1),(1,1,2),(2,2,2),(63,64,65),(64,64,64),(127,127,128),
        (528,529,530),(1,2,118235),(101,101,101),(10000,11389,11389)]
for _ in range(30):plants.append(tuple(sorted(rng.sample(range(1,118236),3))))
for x,y,z in plants:print(x**6+y**6+z**6,x,y,z)
