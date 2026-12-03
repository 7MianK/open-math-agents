#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

using integer = unsigned __int128;
using std::uint64_t;
struct Base {
    int value;
    int mask;
    std::array<uint32_t,3> residues;
    integer sixth;
};
integer sixth(uint64_t n) {
    integer cube=integer(n)*n*n;
    return cube*cube;
}
void decimal(integer n) {
    if(n>=10) decimal(n/10);
    std::cout.put('0'+int(n%10));
}
struct UnitTest{
    unsigned p;
    std::vector<bool> allowed;
};
std::vector<UnitTest> odd_tests(){
    std::vector<UnitTest> tests;
    for(unsigned p=7;p<400;p+=4) {
        bool prime=true;
        for(unsigned k=3;k*k<=p;k+=2) if(p%k==0){prime=false;break;}
        if(!prime)continue;
        std::vector<bool> sixth_power(p),ok(p);
        for(unsigned a=1;a<p;a++)sixth_power[sixth(a)%p]=true;
        // One primitive coordinate is a unit. First normalize it to 1,
        // then restore all possible nonzero sixth-power scalings.
        for(unsigned a=1;a<p;a++)if(sixth_power[a]) {
            ok[a]=true;
            for(unsigned b=1;b<p;b++)if(sixth_power[b])ok[(a*(1+b))%p]=true;
        }
        assert(!ok[0]);
        tests.push_back({p,std::move(ok)});
    }
    return tests;
}
template<typename T> bool local(T n,const std::vector<UnitTest>& tests){
    auto unit=n;int e=0;
    while(!(unit&1)){unit>>=1;++e;}
    if(e%6==0){if((unit&7)!=1)return false;}
    else if(e%6!=1||(unit&3)!=1)return false;
    unit=n;e=0;
    while(unit%3==0){unit/=3;++e;}
    if(e%6||unit%9>2)return false;
    for(const auto &t:tests) {
        unsigned p=t.p;
        auto z=n;
        unsigned rem=z%p;
        if(!rem) {
            int v=0;
            do {z/=p;++v;rem=z%p;}while(!rem);
            if(v%6)return false;
        }
        if(!t.allowed[rem])return false;
    }
    return true;
}
int main(int argc,char**argv){
    if(argc!=4)return 2;
    int low=std::stoi(argv[1]),high=std::stoi(argv[2]);
    bool partial=std::string(argv[3])=="all";
    assert(low>=1&&low<=high&&high<=65000);
    const std::array<int,3> primes={2,3,7};
    std::vector<Base> bases(high+1);
    for(int i=1;i<=high;i++) {
        auto& a=bases[i];a.value=i;a.sixth=sixth(i);a.mask=0;
        for(int k=0;k<3;k++) {
            if(i%primes[k])a.mask|=1<<k;
            a.residues[k]=a.sixth%sixth(primes[k]);
        }
    }
    auto tests=odd_tests();
    struct Pattern{int i,j,k;integer scale;uint64_t before=0,after=0;};
    std::vector<Pattern> patterns;
    for(int i=0;i<8;i++)for(int j=i;j<8;j++)for(int k=j;k<8;k++){
        if((i&j)||(j&k)||(k&i))continue;
        int m=i|j|k;if(!partial&&m!=7)continue;
        int scale=1;for(int h=0;h<3;h++)if(m&(1<<h))scale*=primes[h];
        patterns.push_back({i,j,k,sixth(scale)});
    }
    for(int f=low;f<=high;f++) {
        if(bases[f].mask!=7)continue;
        std::array<std::vector<int>,8> choices;
        for(int x=1;x<f;x++){
            const auto& a=bases[x];
            bool keep=true;
            for(int k=0;k<3;k++)if((a.mask&(1<<k))&&a.residues[k]!=bases[f].residues[k]){keep=false;break;}
            if(keep)choices[a.mask].push_back(x);
        }
        for(auto& pat:patterns){
            for(int a:choices[pat.i])for(int b:choices[pat.j]){
                if(pat.i==pat.j&&b<a)continue;
                auto ab=bases[a].sixth+bases[b].sixth;
                if(ab>=bases[f].sixth)continue;
                auto r=bases[f].sixth-ab;
                auto g=std::gcd(f,std::gcd(a,b));
                for(int c:choices[pat.k]){
                    if(pat.k==pat.j&&c<b)continue;
                    if(bases[c].sixth>=r)break;
                    if(std::gcd(g,c)!=1)continue;
                    ++pat.before;
#ifdef COUNTS_ONLY
                    continue;
#endif
                    auto n=(r-bases[c].sixth)/pat.scale;
                    assert(n*pat.scale==r-bases[c].sixth);
                    bool ok=n<=UINT64_MAX?local(uint64_t(n),tests):local(n,tests);
                    if(!ok)continue;
                    ++pat.after;
                    std::array<int,3> abc={a,b,c}; std::sort(abc.begin(),abc.end());
                    std::cout<<f<<' '<<abc[0]<<' '<<abc[1]<<' '<<abc[2]<<' ';decimal(n);std::cout<<'\n';
                }
            }
        }
    }
    for(auto &p:patterns)std::cerr<<p.i<<p.j<<p.k<<' '<<p.before<<' '<<p.after<<'\n';
}
