#include "finite_cubic.hpp"

Local local(int p, int n) {
    Mask full = ~Mask(0) >> (64-n);
    Local l=field(p);
    l.by_ratio.resize(p+1);
    for (int r=0; r<=p; ++r) for (int side=0;side<2;++side) {
        Classes &c = l.by_ratio[r][side];
        int y = side ? residue(-r,p) : r;
        int k = (1 + power(y,3,p))%p;
        if (r==p || !k) { c={full,full}; continue; }
        Point base=from_cubic(1,y,k,l);
        Point z;
        for (int m=0;m<n;++m) {
            z=add(z,base,l);
            Mask bit=Mask(1)<<m;
            if (z.x < 0) {
                // At O on the cubic, y/x=-1. Opposite square classes cannot agree.
                if (l.character[p-1]==1) { c.square|=bit; c.nonsquare|=bit; }
            } else if (z.x==0) { c.square|=bit; c.nonsquare|=bit; }
            else {
                auto [first,second]=to_cubic(z,k,l);
                int u=l.character[first], v=l.character[second];
                if (u>=0 && v>=0) c.square|=bit;
                if (u<=0 && v<=0) c.nonsquare|=bit;
            }
        }
    }
    return l;
}

bool possible_valuation(int f, int e) {
    // The valuations of the product of two primitive sums of sixth powers are
    // 0 mod 6 at 3 and 7, and in {0,1,2} mod 6 at 2. Rational sixth rescaling is free.
    if ((f&e&1) && (f-e)%32 && (f+e)%32) return false;
    if (f%3 && e%3 && (f-e)%243 && (f+e)%243) return false;
    if (f%7 && e%7) {
        const int mod=117649; // 7^6
        auto sixth = [mod](long long x) { long long y=(x*x%mod)*x%mod; return y*y%mod; };
        if (sixth(f)!=sixth(e)) return false;
    }
    return true;
}
int main(int argc, char **argv) {
    if(argc!=4) return 1;
    int h=std::stoi(argv[1]), n=std::stoi(argv[2]), pmax=std::stoi(argv[3]);
    if(n<2 || n>64 || pmax>1000 || h>1000000) return 1;
    std::vector<Local> primes;
    for(int p=5;p<=pmax;++p) if(prime(p)) primes.push_back(local(p,n));
    Mask full=~Mask(0)>>(64-n);
    std::uint64_t ratios=0, candidates=0, arith=0;
    std::vector<std::array<Classes,2>> data;
    for(int f=2;f<=h;++f) for(int e=1;e<f;++e) {
        if(std::gcd(e,f)!=1) continue;
        ++ratios;
        if(!possible_valuation(f,e)) continue;
        ++arith;
        Mask plus=full, minus=full&~Mask(1); // The initial minus point has opposite signs.
        data.clear();
        for(const auto &l:primes) {
            int v=f%l.p;
            int r=v==0?l.p:(e%l.p)*l.inverse[v]%l.p;
            const auto &pair=l.by_ratio[r];
            plus &= pair[0].square|pair[0].nonsquare;
            minus &= pair[1].square|pair[1].nonsquare;
            if (!plus || !minus) break;
            data.push_back(pair);
        }
        while (plus && minus) {
            int a=std::countr_zero(plus); plus&=plus-1;
            Mask bit=Mask(1)<<a, ns=minus;
            for(const auto &pair:data) {
                Mask same=0;
                if(pair[0].square&bit) same|=pair[1].square;
                if(pair[0].nonsquare&bit) same|=pair[1].nonsquare;
                ns &= same;
                if (!ns) break;
            }
            while(ns) {
                int b=std::countr_zero(ns); ns&=ns-1;
                std::cout<<f<<' '<<e<<' '<<a+1<<' '<<b+1<<'\n'; ++candidates;
            }
        }
    }
    std::cerr<<"F<="<<h<<" multipliers<="<<n<<" primes<="<<pmax<<" primitive ratios="<<ratios<<" valuation survivors="<<arith<<" sieve survivors="<<candidates<<'\n';
}
