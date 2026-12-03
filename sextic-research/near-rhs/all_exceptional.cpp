#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <vector>

using wide=mpz_class;
using u64=std::uint64_t;
using u128=unsigned __int128;
using tuple5=std::array<u64,5>;
static wide sixth(u64 x) {wide result; mpz_ui_pow_ui(result.get_mpz_t(),x,6); return result;}
static u128 smallSixth(u64 x) {u128 y=u128(x)*x*x;return y*y;}
static u64 integerRoot(const wide& n,u64 maxBase) {
    u64 lo=0,hi=maxBase;
    while(lo<hi) { auto x=(lo+hi+1)/2; if(sixth(x)<=n) lo=x;else hi=x-1; }
    return lo;
}
struct Class {
    unsigned p, modulus, step, inverse;
    std::vector<unsigned> roots;
    explicit Class(unsigned prime):p(prime),modulus(unsigned(smallSixth(p))),step(42/p),inverse(1){
        while((u64(inverse)*step)%modulus!=1)++inverse;
        for(unsigned r=0;r<modulus;r++) if(smallSixth(r)%modulus==1)roots.push_back(r);
    }
    template<class Func> void each(u64 f,u64 lo,u64 hi,Func act) const {
        if(lo>hi)return;
        u64 first=(lo+step-1)/step,last=hi/step;
        std::vector<unsigned> offsets;
        for(unsigned r:roots)offsets.push_back(unsigned((((f%modulus)*r)%modulus)*inverse%modulus));
        std::sort(offsets.begin(),offsets.end());
        for(u64 k=first/modulus;k<=last/modulus;k++){
            for(unsigned z:offsets) {
                u64 b=k*modulus+z;
                if(b>=first && b<=last)act(b*step);
            }
        }
    }
};

struct PairSet {
    unsigned bound;
    std::vector<u128> powers, sums;
    std::array<unsigned,9> moduli{512,81,49,13,19,31,37,43,61};
    std::array<std::array<bool,512>,9> possible{};
    explicit PairSet(unsigned n,bool store=true):bound(n),powers(n+1){
        for(unsigned j=0;j<moduli.size();j++){
            unsigned mod=moduli[j];std::vector<unsigned> vals(mod);
            for(unsigned a=0;a<mod;a++) vals[a]=unsigned(smallSixth(a)%mod);
            for(auto x:vals)for(auto y:vals)possible[j][(x+y)%mod]=true;
        }
        for(unsigned i=1;i<=n;i++)powers[i]=smallSixth(i);
        if(!store || n>8192)return;
        sums.reserve(u64(n)*(n+1)/2);
        for(unsigned y=1;y<=n;y++)for(unsigned x=1;x<=y;x++)sums.push_back(powers[x]+powers[y]);
        std::sort(sums.begin(),sums.end());
    }
    std::optional<std::array<u64,2>> find(const wide& value) const {
        u128 s=0; size_t words=0;
        if(mpz_sizeinbase(value.get_mpz_t(),2)>128)throw std::runtime_error("pair overflow");
        mpz_export(&s,&words,-1,sizeof(s),0,0,value.get_mpz_t());
        return fromU128(s);
    }
    std::optional<std::array<u64,2>> fromU128(u128 s) const {
        if(s%7>2 || s%9>2)return {};
        for(unsigned j=0;j<moduli.size();j++) if(!possible[j][unsigned(s%moduli[j])])return {};
        if(sums.empty()){
            unsigned lo=1,hi=unsigned(std::upper_bound(powers.begin(),powers.end(),s)-powers.begin()-1);
            while(lo<=hi){
                u128 v=powers[lo]+powers[hi];
                if(v<s)++lo;
                else if(v>s)--hi;
                else return std::array<u64,2>{42*lo,42*hi};
            }
            return {};
        }
        if(!std::binary_search(sums.begin(),sums.end(),s))return {};
        for(unsigned x=1;x<=bound && powers[x]*2<=s;x++){
            auto j=std::lower_bound(powers.begin()+x,powers.end(),s-powers[x]);
            if(j!=powers.end() && *j==s-powers[x]) return std::array<u64,2>{42*x,42*u64(j-powers.begin())};
        }
        throw std::runtime_error("pair reconstruction");
    }
};


struct Counts {u64 separate=0, together=0, triples=0;};
static std::optional<tuple5> solve(u64 f,u64 z,const wide& target,unsigned r,unsigned bound,Counts& cnt) {
    unsigned t=r==3?7:3;
    Class c2(2),ct(t);
    PairSet pairs(bound,false);
    wide unit=sixth(42), residual=target-sixth(z);
    u64 cap=integerRoot(residual,f-1);
    std::vector<std::pair<u64,wide>> bs;
    ct.each(f,1,cap,[&](u64 b){bs.emplace_back(b,sixth(b));});
    std::optional<tuple5> hit;
    auto save=[&](u64 a,u64 b,std::array<u64,2> q){
        tuple5 terms{z,a,b,q[0],q[1]};std::sort(terms.begin(),terms.end());
        wide sum=0;for(auto x:terms)sum+=sixth(x);
        if(sum!=target)throw std::runtime_error("candidate equality");
        hit=terms;
    };
    c2.each(f,1,cap,[&](u64 a){
        if(hit)return;
        wide remain=residual-sixth(a);
        for(const auto& [b,p]:bs) {
            if(p+2*unit>remain)break;
            ++cnt.separate;
            wide diff=remain-p;
            if(diff%unit!=0)throw std::runtime_error("separate CRT");
            if(auto q=pairs.find(diff/unit)){save(a,b,*q);return;}
        }
    });
    if(hit)return hit;
    // A is the simultaneous 2- and t-exception. All other three terms
    // are multiples of 42, and at least one is <= the cubic-symmetry cap.
    for(u64 a=r;a<=cap;a+=r){
        if(a%2==0 || a%t==0 || smallSixth(a%64)%64!=smallSixth(f%64)%64 ||
           smallSixth(a%ct.modulus)%ct.modulus!=smallSixth(f%ct.modulus)%ct.modulus)continue;
        wide diff=residual-sixth(a);
        if(diff%unit!=0)throw std::runtime_error("coalesced CRT");
        wide val=diff/unit;
        if(val<3)continue;
        u128 s=0;size_t words=0;
        if(mpz_sizeinbase(val.get_mpz_t(),2)>128)throw std::runtime_error("unsigned range");
        mpz_export(&s,&words,-1,sizeof(s),0,0,val.get_mpz_t());
        ++cnt.together;
        for(unsigned i=1;i<=bound && pairs.powers[i]*3<=s;i++){
            ++cnt.triples;
            if(auto q=pairs.fromU128(s-pairs.powers[i])){save(a,42*u64(i),*q);return hit;}
        }
    }
    return {};
}
static void tests(){
    for(unsigned r:{3,7})for(bool join:{false,true}){
        unsigned t=r==3?7:3;
        u64 z=42/r,a=join?r:21,b=join?42:42/t;
        tuple5 original=join?tuple5{z,a,42,84,126}:tuple5{z,a,b,42,84};
        std::sort(original.begin(),original.end());
        wide target=0;for(auto x:original)target+=sixth(x);
        // Only f's residues matter in these planted tests.
        u64 f=join?a:21;
        while(f<(u64)1000 || f%u64(smallSixth(t))!=(join?a:b)%u64(smallSixth(t)))f+=64;
        while(f%u64(smallSixth(r))!=z%u64(smallSixth(r))) f+=64*u64(smallSixth(t));
        Counts cnt; auto hit=solve(f,z,target,r,3,cnt);
        if(hit!=original)throw std::runtime_error("planted branch enumeration");
    }
    std::cout<<"Passed positive planted witnesses for each of the four (3/7, separate/coincident) branches.\n";
}
int main(int argc,char**argv){
    if(argc==2 && std::string(argv[1])=="--self-test"){tests();return 0;}
    if(argc!=2)return 2;
    u64 f=std::stoull(argv[1]);
    if(f<=1 || f>10000000000ULL || std::gcd(f,u64(42))!=1)return 2;
    u64 z=f-1;unsigned r=z%7?7:3;
    auto g=std::gcd(z,u64(42));
    if(g!=6 && g!=14)return 2;
    unsigned mod=unsigned(smallSixth(r));
    if(smallSixth(z%mod)%mod!=smallSixth(f%mod)%mod)return 2;
    wide target=sixth(f), rem=target-sixth(z);
    auto bound=integerRoot(rem,f-1)/42;
    if(!bound || bound>2000000)return 2;
    Counts cnt;auto hit=solve(f,z,target,r,bound,cnt);
    std::cout<<"f="<<f<<" gcd="<<g<<" bound="<<bound<<(hit?" FOUND":" NONE")<<" separate="<<cnt.separate<<" coincident="<<cnt.together<<" triple_pair_queries="<<cnt.triples;
    if(hit) for(auto x:*hit)std::cout<<" "<<x;
    std::cout<<"\n";
}
