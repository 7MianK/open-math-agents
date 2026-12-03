from coupled import *
def main():
    r=json.loads((OLD/'case-0-5-44.json').read_text());n,H=r['N'],r['H']
    assert Fraction(n)==Fraction(1)**6+Fraction(44,5)**6+Fraction(117,5)**6
    cs=[generate([0,0,H**j*n**3]) for j in (1,2)]
    idx=[0,7];sz=[1<<len(c['covers']) for c in cs]
    live={i:{(x,y) for x in range(sz[0]) for y in range(sz[1])} for i in idx}
    for p in primerange(5,401):
        rr=signatures(r,idx,int(p),cs)
        if rr:
            for i in idx:live[i]&=rr[i]
    assert all(live.values())
    print('Exact positive planted identities survive both element representatives and joint global 2-cover labels:',{i:sorted(v) for i,v in live.items()})
if __name__=='__main__': main()
