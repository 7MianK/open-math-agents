#include <algorithm>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <unordered_map>
#include <vector>
#include <gmpxx.h>
using U=std::uint64_t;
U hashprime(U x){x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);}
struct Pair{int a,b;U s;};struct Option{int v;U hash;};
int unit3(int n){int e=0;while(n%3==0){n/=3;e^=1;}return 2*e+(n%3+3)%3-1;}
U cube(U z){return z*z*z;}
int main(int argc,char**argv){
    assert(argc==3);int T=std::stoi(argv[1]),W=std::stoi(argv[2]);std::ifstream ps("reverse-index.txt");assert(ps);
    std::unordered_multimap<U,Pair> tab;constexpr U bits=(1u<<24)-1;std::vector<U> flag((bits+1)/64);
    int a,b,k;U p,s;
    while(ps>>a>>b>>s>>k){U h=0;while(k--){ps>>p;h^=hashprime(p);}tab.emplace(h,Pair{a,b,s});flag[(h&bits)>>6]|=U(1)<<(h&63);}
    int H=std::max(T,W),cap=3*H*H+3;std::vector<unsigned> spf(cap);std::vector<U> h(cap);
    for(int z=2;z<cap;z++){if(!spf[z]){spf[z]=z;if(static_cast<U>(z)*z<cap)for(int j=z*z;j<cap;j+=z)if(!spf[j])spf[j]=z;}h[z]=h[z/spf[z]]^hashprime(spf[z]);}
    U totals=0,match=0,positive=0,neg=0;
    for(int z=2;z<=T;z++){
        std::vector<Option> us,ws;
        for(int u=1;u<z;u++)if(unit3(u)==unit3(z))us.push_back({u,h[z-u]^h[z*z+z*u+u*u]});
        for(int w=1-z;w<=W;w++)if(w&&unit3(w)==unit3(z))ws.push_back({w,h[z+w]^h[z*z-z*w+w*w]});
        for(auto u:us)for(auto w:ws){
            totals++;U key=u.hash^w.hash;
            if(!(flag[(key&bits)>>6]>>(key&63)&1))continue;
            auto [it,end]=tab.equal_range(key);
            for(;it!=end;++it){if(std::gcd(z,std::gcd(u.v,w.v))!=1)continue;match++;
                mpz_class num=cube(z)-cube(u.v),den=w.v<0?cube(z)-cube(-w.v):cube(z)+cube(w.v);
                if(num>=den)continue;
                den*=it->second.s;mpz_class g,d,rr;mpz_gcd(g.get_mpz_t(),num.get_mpz_t(),den.get_mpz_t());num/=g;den/=g;
                if(!mpz_root(rr.get_mpz_t(),num.get_mpz_t(),6)||!mpz_root(d.get_mpz_t(),den.get_mpz_t(),6))continue;
                auto N=it->second;std::cout<<N.a<<" "<<N.b<<" "<<rr<<" "<<d<<" "<<u.v<<" "<<w.v<<" "<<z<<std::endl;
                if(w.v<0)neg++;else positive++;
            }
        }
    }
    std::cerr<<"searched "<<totals<<" primitive squareclass matches "<<match<<" positive "<<positive<<" signed "<<neg<<std::endl;
}
