"""Exercise the complete congruence and reconstruction paths with an external prime."""
from math import prod
from scan import PS, Search, crt

def main():
    S=Search(1000)
    for mask in range(8):
        x=11*prod(p for j,p in enumerate(PS) if not mask>>j&1)
        ys=[42//p for j,p in enumerate(PS) if not mask>>j&1]
        ys+=(4-len(ys))*[42]
        N=x**6+sum(y**6 for y in ys)
        mod=[p**6 for p in PS]
        selected=[x if mask>>j&1 else 42//p for j,p in enumerate(PS)]
        F=crt(selected,mod)+prod(mod)
        assert (N-F**6)%prod(mod)==0
        hits=S.check(F,x-1,x+1,N)
        assert tuple(sorted(ys))+(x,) in hits
    print("All 8 unit masks recovered their planted tuple, including a factor 11 in X.")
    for F in range(5,125):
        if not all(F%p for p in PS):continue
        assert not S.check(F,1,F-1)
    print("Checked all unrestricted X for primitive-eligible F below 125.")
if __name__=='__main__':main()
