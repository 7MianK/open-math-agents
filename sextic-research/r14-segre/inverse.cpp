#include "finite_cubic.hpp"

struct InverseTable {
    int p;
    std::vector<int> inverses;
    // Entry(ratio,m) masks all possible n for each orientation of the two endpoints.
    std::vector<std::vector<std::array<Mask,2>>> allowed;
};
InverseTable inverse_table(int p,int mmax,int nmax) {
    const Local l=field(p);
    const Mask full=~Mask(0)>>(64-nmax);
    InverseTable table{p,l.inverse,{}};
    table.allowed.resize(p+1, std::vector<std::array<Mask,2>>(mmax,{full,full}));
    for (int t=0;t<p;++t) {
        int u=t*t%p, k=(1+power(u,3,p))%p;
        if(!k) continue;
        Point start=from_cubic(1,u,k,l), z;
        for(int m=0;m<mmax;++m) {
            z=add(z,start,l);
            if(z.x<=0) continue;
            auto [f,e]=to_cubic(z,k,l);
            int h=residue(power(f,3,p)-power(e,3,p),p);
            if(!h) continue;
            Point q=from_cubic(f,residue(-e,p),h,l), w;
            auto &masks=table.allowed[t][m];
            masks={0,0};
            for(int n=0;n<nmax;++n) {
                w=add(q,w,l);
                Mask bit=Mask(1)<<n;
                if(w.x<=0) {
                    if(w.x==0 || l.character[p-1]==1) { masks[0]|=bit; masks[1]|=bit; }
                    continue;
                }
                auto [a,b]=to_cubic(w,h,l);
                if(l.character[a]>=0 && l.character[b]>=0) masks[0]|=bit;
                if(l.character[residue(-a,p)]>=0 && l.character[residue(-b,p)]>=0) masks[1]|=bit;
            }
        }
    }
    return table;
}
int main(int argc,char **argv) {
    if(argc!=5)return 1;
    int height=std::stoi(argv[1]), mmax=std::stoi(argv[2]), nmax=std::stoi(argv[3]), pmax=std::stoi(argv[4]);
    if(height>1000000 || mmax<1 || mmax>64 || nmax<2 || nmax>64 || pmax>1000)return 1;
    std::vector<InverseTable> tables;
    for(int p=5;p<=pmax;++p)if(prime(p)) tables.push_back(inverse_table(p,mmax,nmax));
    Mask initial=(~Mask(0)>>(64-nmax))&~Mask(1); // n=1 cannot have two positive coordinates.
    std::vector<std::array<Mask,2>> live(mmax);
    std::uint64_t ratios=0,survivors=0;
    for(int den=2;den<=height;++den)for(int num=1;num<den;++num) {
        if(std::gcd(num,den)>1)continue;
        ++ratios;
        for(auto &m:live) m={initial,initial};
        // Doubling a positive pair on x^3+y^3=K yields opposite signs.
        if(mmax>=2)live[1]={0,0};
        for(const auto &s:tables) {
            int v=den%s.p;
            int t=v ? (num%s.p)*s.inverses[v]%s.p : s.p;
            bool any=false;
            for(int m=0;m<mmax;++m)for(int orientation=0;orientation<2;++orientation) {
                live[m][orientation]&=s.allowed[t][m][orientation];
                any |= live[m][orientation]!=0;
            }
            if(!any)break;
        }
        for(int m=0;m<mmax;++m)for(int o=0;o<2;++o) {
            Mask ns=live[m][o];
            while(ns) {
                int n=std::countr_zero(ns);ns&=ns-1;
                std::cout<<num<<' '<<den<<' '<<m+1<<' '<<n+1<<' '<<o<<'\n';++survivors;
            }
        }
    }
    std::cerr<<"seed height="<<height<<" multiples="<<mmax<<","<<nmax<<" primes<="<<pmax
             <<" primitive seeds="<<ratios<<" oriented sieve survivors="<<survivors<<'\n';
}
