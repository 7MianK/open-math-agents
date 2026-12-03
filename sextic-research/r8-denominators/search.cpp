// Exact primitive rational ternary-sixth search, sorted by x<=y<=z.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
#include <gmpxx.h>
using u128=unsigned __int128;
constexpr std::array<unsigned,8> anisotropic{2,3,7,31,67,79,139,223};
constexpr std::array<unsigned,43> zmods{64,81,49,13,19,31,37,43,61,67,73,79,97,103,109,127,139,151,157,163,181,193,199,211,223,229,241,271,277,283,307,313,331,337,349,367,373,379,397,169,361,121,529};
constexpr std::array<unsigned,18> ymods{247,217,37,43,61,73,79,97,109,127,151,163,181,193,211,229,241,271};
template<class I>I sixth(uint32_t u){I t=I(u)*u*u;return t*t;}
long double approximate(u128 n){return static_cast<long double>(n);}
long double approximate(const mpz_class& n){return n.get_d();}
unsigned residue(u128 n,unsigned mod){return n%mod;}
unsigned residue(const mpz_class& n,unsigned mod){return mpz_fdiv_ui(n.get_mpz_t(),mod);}
u128 narrow(const mpz_class& n){u128 result=0;size_t count=0;mpz_export(&result,&count,1,sizeof(result),0,0,n.get_mpz_t());return result;}
template<class I>unsigned root(I n){
    unsigned k=std::pow(approximate(n),1.L/6);
    while(sixth<I>(k)>n)--k;
    while(sixth<I>(k+1)<=n)++k;
    return k;
}
struct Screen{
    unsigned m;
    uint32_t reciprocal;
    std::vector<uint64_t> masks;
    unsigned offset(unsigned value) const {
        uint32_t q=(uint64_t(value)*reciprocal)>>32;
        uint32_t r=value-q*m;
        return r>=m?r-m:r;
    }
    Screen(unsigned p,bool pair):m(p),reciprocal((uint64_t(1)<<32)/m),masks(m*m){
        std::vector<unsigned> sixths(m);std::vector<bool> allowed(m);
        for(unsigned i=0;i<m;i++)sixths[i]=sixth<u128>(i)%m;
        if(pair){for(auto a:sixths)for(auto b:sixths)allowed[(a+b)%m]=true;}
        else for(auto a:sixths)allowed[a]=true;
        for(unsigned t=0;t<m;t++){
            auto valid=[&](unsigned i){return bool(allowed[(t+m-sixths[i%m])%m]);};
            uint64_t word=0;
            for(unsigned i=0;i<64;i++)if(valid(i))word|=uint64_t(1)<<i;
            for(unsigned i=0;i<m;i++){
                masks[t*m+i]=word;
                word=(word>>1)|(uint64_t(valid(i+64))<<63);
            }
        }
    }
};
struct Tables{
    std::vector<Screen> z,y;
    Tables(){for(auto m:zmods)z.emplace_back(m,true);for(auto m:ymods)y.emplace_back(m,false);}
};
// After intersecting a handful of strong screens, enumerate individual bits
// only in surviving words. Each further modulus tests all 64 positions at once.
template<class I,class Fn>void visit(I value,unsigned lo,unsigned hi,const std::vector<Screen>& tables,Fn found){
    if(hi<lo)return;
    std::array<const uint64_t*,64> masks;
    for(size_t j=0;j<tables.size();j++){
        unsigned m=tables[j].m, r=residue(value,m);
        masks[j]=tables[j].masks.data()+r*m;
    }
    for(unsigned start=lo;start<=hi;start+=64){
        uint64_t bits=~uint64_t(0);
        if(hi-start<63)bits=(uint64_t(1)<<(hi-start+1))-1;
        for(size_t j=0;j<tables.size() && bits;j++)bits &= masks[j][tables[j].offset(start)];
        while(bits){unsigned b=std::countr_zero(bits);bits&=bits-1;found(start+b);}
    }
}
struct Stats{uint64_t z=0,y=0,hits=0;bool plant=false;};
template<class I>Stats solve(I value,unsigned denominator,const Tables& tab,const std::array<unsigned,3>& expected){
    Stats s;
    unsigned lo=root<I>((value-1)/3)+1,hi=root<I>(value);
    visit(value,lo,hi,tab.z,[&](unsigned z){
        I z6=sixth<I>(z),rem=value-z6;if(!rem)return;++s.z;
        unsigned lower=root<I>((rem-1)/2)+1,upper=std::min(z,root<I>(rem-1));
        visit(rem,lower,upper,tab.y,[&](unsigned y){
            ++s.y;I x6=rem-sixth<I>(y);unsigned x=root<I>(x6);
            if(x==0||x>y||sixth<I>(x)!=x6||std::gcd(std::gcd(x,y),std::gcd(z,denominator))!=1)return;
            ++s.hits;
            std::array<unsigned,3> tuple{x,y,z};s.plant|=tuple==expected;
            if(expected[0]==0)std::cout<<"WITNESS "<<denominator<<' '<<x<<' '<<y<<' '<<z<<'\n';
        });
    });
    return s;
}
int main(){
    Tables tables;std::string word;unsigned d;std::array<unsigned,3> plant;
    while(std::cin>>word>>d>>plant[0]>>plant[1]>>plant[2]){
        mpz_class n(word);
        if(!d || d>10000 || !n || n>(mpz_class(1)<<160))throw std::runtime_error("input out of supported bounds");
        mpz_class target=n*sixth<mpz_class>(d);
        if(target>=sixth<mpz_class>(4000000000U))throw std::runtime_error("coordinate limit");
        auto bad=std::find_if(anisotropic.begin(),anisotropic.end(),[&](unsigned p){return d%p==0;});
        if(bad!=anisotropic.end()){
            if(plant[0])throw std::runtime_error("incorrectly rejected a planted tuple");
            std::cout<<"d="<<d<<" LOCAL "<<*bad<<'\n';continue;
        }
        Stats s;
        // Keep headroom above the target for the exact upper-root correction.
        if(target<(mpz_class(1)<<126))s=solve(narrow(target),d,tables,plant);
        else s=solve(target,d,tables,plant);
        if(plant[0]&&!s.plant)throw std::runtime_error("planted nonintegral tuple not recovered");
        std::cout<<"d="<<d<<(plant[0]?" PLANTED ":" SEARCHED ")<<s.z<<' '<<s.y<<' '<<s.hits<<'\n'<<std::flush;
    }
}
