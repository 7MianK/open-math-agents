from collections import Counter
from fractions import Fraction as Q
from math import gcd
from pathlib import Path
import csv,re,itertools,json,hashlib
from html.parser import HTMLParser
ROOT=Path(__file__).resolve().parent
def terms(s):
    if not re.fullmatch(r'[0-9·^\s+]+',s):return
    return [int(x) for c,x in re.findall(r'(?:(\d+)·)?(\d+)\^6',s) for _ in range(int(c or 1))]
def source(files):
    out=set()
    def add(a,b):
        assert a and b and min(a+b)>0 and sum(x**6 for x in a)==sum(x**6 for x in b)
        g=gcd(*a,*b);a,b=sorted(tuple(sorted(x//g for x in ar)) for ar in (a,b))
        if not set(a)&set(b):out.add((a,b))
    for p in files[:3]:
        for r in csv.DictReader(Path(p).read_text().splitlines()):
            a,b=r['Identity'].split('=');add(terms(a),terms(b))
    for l in Path(files[3]).read_text(encoding='latin1').splitlines():
        k=re.match(r'^\(6,\d+,\d+\)\s+([0-9+]+)=([0-9+]+)',l)
        if k:add(*[list(map(int,s.split('+'))) for s in k.groups()])
    class M(HTMLParser):
        def __init__(self):super().__init__();self.cells=[]
        def handle_starttag(self,tag,attrs):
            if tag=='tr':self.cells=[]
            if tag=='img':
                alt=dict(attrs).get('alt','')
                if '^6' in alt or alt.strip()=='=':self.cells.append(alt)
        def handle_endtag(self,tag):
            if tag=='tr' and self.cells:
                text=re.sub(r'\s*\+\s*','+',''.join(self.cells).replace('\n =','='))
                for s in text.splitlines():
                    parts=[terms(t.strip().strip('.')) for t in s.split('=')]
                    if any(not p for p in parts):continue
                    for a,b in itertools.combinations(parts,2):add(a,b)
                self.cells=[]
    M().feed(Path(files[4]).read_text())
    return sorted(out)
def mask(a,b):
    bits=0
    for i,p in enumerate((2,3,7)):
        if b%p==0:return None
        if a%p:
            if (a**6-b**6)%p**6:return None
            bits+=1<<i
    return bits

if __name__=='__main__':
    import sys
    rows=source(sys.argv[1:]);allr=set();refs={}
    for i,(a,b) in enumerate(rows):
        for u,v in itertools.combinations(sorted(set(a+b)),2):
            r=Q(u,v)
            allr.add(r);refs.setdefault(r,i)
    rr=sorted((r.numerator,r.denominator,m,refs[r]) for r in allr if (m:=mask(r.numerator,r.denominator)) is not None)
    print(len(rows),len(allr),len(rr),Counter(x[2] for x in rr))
    (ROOT/'ratios.json').write_text(json.dumps(rr,separators=(',',':'))+'\n')
    (ROOT/'donors.json').write_text(json.dumps(rows,separators=(',',':'))+'\n')
    (ROOT/'source-digests.json').write_text(json.dumps([hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in sys.argv[1:]])+'\n')
