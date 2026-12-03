#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <gmpxx.h>
#include <iostream>
#include <numeric>
#include <vector>
struct Residues {
    unsigned long p;
    std::vector<unsigned long> values;
};
std::vector<Residues> factors, filters;
std::vector<mpz_class> moduli;
std::vector<unsigned long> inverses;
mpz_class N, bound, bbound, mod;
uint64_t visited=0, small=0, primitive=0, passed=0, hits=0;
struct Scratch {
    mpz_class r0,r1,s0,s1,q,r,s;
};
Scratch work;
std::vector<Residues> readlist() {
    size_t n;
    std::cin>>n;
    std::vector<Residues> a(n);
    for(auto &row:a) {
        size_t k;std::cin>>row.p>>k;
        row.values.resize(k);
        for(auto &v:row.values)std::cin>>v;
    }
    return a;
}
void test(const mpz_class& d,const mpz_class& b) {
    const mpz_class z=5*b;
    if (d<=0 || d>=z || z>bound) return;
    ++small;
    if (gcd(d,z)!=1) return;
    ++primitive;
    for(auto &row:filters) {
        const auto a=mpz_fdiv_ui(d.get_mpz_t(),row.p);
        const auto h=mpz_fdiv_ui(b.get_mpz_t(),row.p);
        bool ok=false;
        for(auto v:row.values) if((__uint128_t)v*h%row.p==a) {ok=true;break;}
        if(!ok)return;
    }
    ++passed;
    mpz_class H,t,tmp;
    for(auto x:std::vector<mpz_class>{z-d,z,z+d}) {
        mpz_pow_ui(tmp.get_mpz_t(),x.get_mpz_t(),6);
        H+=tmp;
    }
    if(!mpz_divisible_p(H.get_mpz_t(),N.get_mpz_t()))return;
    tmp=H/N;
    if(mpz_root(t.get_mpz_t(),tmp.get_mpz_t(),6)) {
        ++hits;
        std::cout<<"point "<<d<<" "<<z<<" "<<t<<"\n";
    }
}
void reconstruct(const mpz_class &r) {
    ++visited;
    auto &w=work;
    w.r0=mod;w.r1=r;w.s0=0;w.s1=1;
    while(w.r1>bound) {
        mpz_tdiv_qr(w.q.get_mpz_t(),w.r.get_mpz_t(),w.r0.get_mpz_t(),w.r1.get_mpz_t());
        w.s=w.s0;mpz_submul(w.s.get_mpz_t(),w.q.get_mpz_t(),w.s1.get_mpz_t());
        w.r0.swap(w.r1);w.r1.swap(w.r);w.s0.swap(w.s1);w.s1.swap(w.s);
    }
    // At most one convergent can have 0<d<=B and 0<b<=B/5:
    // after the first remainder <=B, the next denominator is >=(M-B*b)/B>B/5.
    if(w.s1>0 && w.s1<=bbound)test(w.r1,w.s1);
}
void enumerate(size_t i,const mpz_class &r) {
    if(i==factors.size()){reconstruct(r);return;}
    const auto &f=factors[i];auto rmod=mpz_fdiv_ui(r.get_mpz_t(),f.p);
    for(auto y:f.values) {
        auto a=(unsigned long)(((__uint128_t)inverses[i]*((y+f.p-rmod)%f.p))%f.p);
        enumerate(i+1,r+moduli[i]*a);
    }
}
int main(){
    std::cin>>N>>bound;factors=readlist();filters=readlist();
    mod=1;bbound=bound/5;
    for(auto &f:factors){
        moduli.push_back(mod);
        mpz_class inv,p=f.p;
        if(!mpz_invert(inv.get_mpz_t(),mod.get_mpz_t(),p.get_mpz_t()))std::abort();
        inverses.push_back(inv.get_ui());mod*=p;
    }
    assert(2*bound*bbound<mod);
    enumerate(0,0);
    std::cout<<"bound "<<bound<<" directions "<<visited<<" positive "<<small<<" primitive "<<primitive<<" after filters "<<passed<<" hits "<<hits<<"\n";
}
