#include "finite_cubic.hpp"
#include <algorithm>
#include <limits>

struct SectionIndex { int a, b; };
struct SectionTable {
    int p;
    std::vector<int> inverses;
    // Entries are indexed by the parameter s, section index, and endpoint order.
    std::vector<std::array<Mask,2>> allowed;
};
Point negate(Point v, int p) { return {v.x,residue(-v.y,p)}; }
SectionTable section_table(int p, const std::vector<SectionIndex> &ix, int limit, int nmax) {
    Local l=field(p);
    Mask full=~Mask(0)>>(64-nmax);
    SectionTable tab{p,l.inverse,std::vector<std::array<Mask,2>>((p+1)*ix.size(),{full,full})};
    for(int s=1;s<p;++s) {
        int t=6*s*s%p, r=t*t%p, k=(1+power(r,3,p))%p;
        if(!k)continue;
        int c=residue((1-power(t,3,p))*l.inverse[6*s%p],p);
        Point p0=from_cubic(1,r,k,l), q0=from_cubic((t+c)%p,residue(t-c,p),k,l);
        std::vector<Point> ps(2*limit+1), qs(limit+1);
        for(int j=1;j<=limit;++j) {
            ps[limit+j]=add(ps[limit+j-1],p0,l);
            ps[limit-j]=negate(ps[limit+j],p);
            qs[j]=add(qs[j-1],q0,l);
        }
        for(std::size_t j=0;j<ix.size();++j) {
            auto [a,b]=ix[j];
            Point z=add(ps[limit+a],qs[b],l);
            if(z.x<=0)continue;
            auto [f,e]=to_cubic(z,k,l);
            int h=residue(power(f,3,p)-power(e,3,p),p);
            if(!h)continue;
            Point q=from_cubic(f,residue(-e,p),h,l), w;
            auto &masks=tab.allowed[s*ix.size()+j];
            masks={0,0};
            for(int n=0;n<nmax;++n) {
                w=add(q,w,l);
                Mask bit=Mask(1)<<n;
                if(w.x<=0) {
                    if(w.x==0 || l.character[p-1]==1) { masks[0]|=bit; masks[1]|=bit; }
                    continue;
                }
                auto [x,y]=to_cubic(w,h,l);
                if(l.character[x]>=0 && l.character[y]>=0) masks[0]|=bit;
                if(l.character[residue(-x,p)]>=0 && l.character[residue(-y,p)]>=0) masks[1]|=bit;
            }
        }
    }
    return tab;
}
int main(int argc,char **argv) {
    if(argc!=5)return 1;
    int height=std::stoi(argv[1]), limit=std::stoi(argv[2]), nmax=std::stoi(argv[3]), pmax=std::stoi(argv[4]);
    if(height<1 || limit<1 || limit>40 || nmax<2 || nmax>64 || pmax>1000)return 1;
    std::vector<SectionIndex> ix;
    for(int b=1;b<=limit;++b)for(int a=-limit;a<=limit;++a)ix.push_back({a,b});
    std::vector<SectionTable> tables;
    for(int p=5;p<=pmax;++p)if(prime(p))tables.push_back(section_table(p,ix,limit,nmax));
    // A positive same-square-class pair cannot be a double, by the fixed curve in even.gp.
    Mask initial=(~Mask(0)>>(64-nmax))&0x5555555555555555ULL&~Mask(1);
    std::vector<std::array<Mask,2>> live(ix.size());
    std::vector<int> active(ix.size());
    std::uint64_t ratios=0,survivors=0;
    for(int den=1;den<=height;++den)for(int num=1;num<=den;++num) {
        if(std::gcd(num,den)>1)continue;
        ++ratios;
        std::fill(live.begin(),live.end(),std::array<Mask,2>{initial,initial});
        std::iota(active.begin(),active.end(),0);
        std::size_t count=ix.size();
        for(const auto &tab:tables) {
            int v=den%tab.p;
            int s=v ? (num%tab.p)*tab.inverses[v]%tab.p : tab.p;
            const auto *row=tab.allowed.data()+s*ix.size();
            std::size_t keep=0;
            for(std::size_t j=0;j<count;++j) {
                int id=active[j];
                live[id][0]&=row[id][0]; live[id][1]&=row[id][1];
                if(live[id][0] || live[id][1])active[keep++]=id;
            }
            count=keep;
            if(!count)break;
        }
        for(std::size_t j=0;j<count;++j)for(int o=0;o<2;++o) {
            int id=active[j]; Mask ns=live[id][o];
            while(ns) {
                int n=std::countr_zero(ns);ns&=ns-1;
                std::cout<<num<<' '<<den<<' '<<ix[id].a<<' '<<ix[id].b<<' '<<n+1<<' '<<o<<'\n';++survivors;
            }
        }
    }
    std::cerr<<"s height="<<height<<" section bound="<<limit<<" inner multiples="<<nmax<<" primes<="<<pmax
             <<" primitive seeds="<<ratios<<" section combinations="<<ix.size()<<" oriented sieve survivors="<<survivors<<'\n';
}
