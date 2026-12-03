#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

using u64=uint64_t; using u128=unsigned __int128; using Four=std::array<u64,4>;
static u128 sixth(u64 n){u128 c=u128(n)*n*n;return c*c;}
static u128 number(const std::string& s){
    u128 n=0;for(char c:s){
        if(c<'0'||c>'9'||n>(~u128(0)-(c-'0'))/10)throw std::runtime_error("bad unsigned integer");
        n=n*10+c-'0';
    }
    return n;
}
static u64 inv(u64 a,u64 m){for(u64 x=1;x<m;x++)if(x*a%m==1)return x;throw std::runtime_error("not a unit");}
static std::vector<u64> roots(u64 m){
    std::vector<u64> rs;for(u64 x=1;x<m;x++)if(sixth(x)%m==1)rs.push_back(x);return rs;
}
static std::vector<u64> mergeRoots(const std::vector<u64>& a,const std::vector<u64>& b){
    std::vector<u64> out;auto iv=inv(64,117649);
    for(u64 x:a)for(u64 y:b)out.push_back(x+64*(((117649+y-x)*iv)%117649));
    return out;
}
struct Class{
    u64 step,mod;std::vector<u64> multipliers;
    Class(u64 s,u64 m,const std::vector<u64>& rs):step(s),mod(m){
        u64 iv=inv(s,m);for(u64 r:rs)multipliers.push_back(r*iv%m);
    }
    template<class Fn> void each(u64 fbar,u64 cap,Fn act) const {
        std::vector<u64> offsets;for(auto z:multipliers)offsets.push_back(fbar*z%mod);
        std::sort(offsets.begin(),offsets.end());
        for(u64 i=0;i<=cap/step;i+=mod)for(auto z:offsets){
            if(i+z>cap/step)break;
            if(i+z)act((i+z)*step);
        }
    }
};
struct Stats{u64 sep=0,joint=0,triple=0;};
struct Solver{
    static constexpr u64 common=5489031744ULL;
    const std::vector<u64> r2=roots(64),r7=roots(117649);
    Class c2{21,64,r2},c7{6,117649,r7},c27{3,64*117649,mergeRoots(r2,r7)};
    std::array<unsigned,9> moduli{512,81,49,13,19,31,37,43,61};
    std::array<std::array<bool,512>,9> ok{};
    std::vector<u128> pows;
    explicit Solver(unsigned bound):pows(bound+1){
        if(common!=sixth(42))throw std::runtime_error("normalizing constant");
        for(unsigned i=1;i<=bound;i++)pows[i]=sixth(i);
        for(unsigned k=0;k<moduli.size();k++){
            unsigned m=moduli[k];std::vector<bool> seen(m);
            for(unsigned v=0;v<m;v++)seen[unsigned(sixth(v)%m)]=true;
            for(unsigned a=0;a<m;a++)if(seen[a])for(unsigned b=0;b<m;b++)if(seen[b])ok[k][(a+b)%m]=true;
        }
    }
    std::optional<std::pair<u64,u64>> pair(u128 s,unsigned n)const{
        if(s<2 || s%7>2 || s%9>2)return {};
        for(unsigned k=0;k<moduli.size();k++)if(!ok[k][unsigned(s%moduli[k])])return {};
        unsigned lo=1,hi=unsigned(std::upper_bound(pows.begin(),pows.begin()+n+1,s)-pows.begin()-1);
        while(lo<=hi){
            u128 v=pows[lo]+pows[hi];
            if(v<s)++lo;else if(v>s)--hi;else return {{42*u64(lo),42*u64(hi)}};
        }
        return {};
    }
    std::optional<Four> solve(u64 fbar,u64 cap,u128 target,Stats& counts)const{
        auto n=unsigned(cap/42);
        if(n>=pows.size() || gcdcheck(fbar)!=1)throw std::runtime_error("case bound/representative");
        std::vector<std::pair<u64,u128>> ys;
        c7.each(fbar,cap,[&](u64 x){ys.emplace_back(x,sixth(x));});
        std::optional<Four> hit;
        auto put=[&](u64 a,u64 b,const std::pair<u64,u64>& xy){
            Four a4{a,b,xy.first,xy.second};std::sort(a4.begin(),a4.end());
            u128 sum=0;for(auto x:a4)sum+=sixth(x);
            if(sum!=target)throw std::runtime_error("reconstruction failed");
            hit=a4;
        };
        c2.each(fbar,cap,[&](u64 a){
            if(hit)return;
            auto rem=target-sixth(a);
            for(const auto& [b,b6]:ys){
                if(b6+2*common>rem)break;
                u128 s=rem-b6;
                if(s%common)throw std::runtime_error("separate CRT");
                ++counts.sep;
                if(auto xy=pair(s/common,n)){put(a,b,*xy);return;}
            }
        });
        if(hit)return hit;
        c27.each(fbar,cap,[&](u64 a){
            if(hit)return;
            auto rem=target-sixth(a);
            if(rem%common)throw std::runtime_error("coincident CRT");
            auto s=rem/common;
            if(s<3)return;
            ++counts.joint;
            for(unsigned b=1;b<=n && pows[b]*3<=s;b++){
                ++counts.triple;
                if(auto xy=pair(s-pows[b],n)){put(a,42*b,*xy);return;}
            }
        });
        return hit;
    }
    static u64 gcdcheck(u64 f){return std::gcd(f,u64(42));}
};
static void selfTest(){
    Solver solver(100);
    for(auto* cls:{&solver.c2,&solver.c7,&solver.c27}){
        u64 fbar=1851019,cap=150000;
        std::vector<u64> got,want;
        cls->each(fbar,cap,[&](u64 x){got.push_back(x);});
        for(u64 x=1;x<=cap;x++)
            if(x%cls->step==0 && sixth(x%cls->mod)%cls->mod==sixth(fbar%cls->mod)%cls->mod)
                want.push_back(x);
        if(got!=want)throw std::runtime_error("CRT oracle mismatch");
    }
    for(bool joined:{false,true}){
        Four original=joined?Four{3,42,84,126}:Four{6,21,42,84};u128 target=0;
        for(auto x:original)target+=sixth(x);
        auto r2=joined?3:21,r7=joined?3:6;
        u64 fbar=r2;while(fbar%117649!=u64(r7) || std::gcd(fbar,u64(42))!=1)fbar+=64;
        u64 cap=1;while(sixth(cap+1)<=target)++cap;
        Stats counts;auto res=solver.solve(fbar,cap,target,counts);
        if(res!=original)throw std::runtime_error("planted four-base solution");
    }
    std::cout<<"Passed direct CRT enumeration for all three base classes through 150000 and planted positive four-term solutions for both exception placements.\n";
}
int main(int argc,char**argv){
    if(argc==2 && std::string(argv[1])=="--self-test"){selfTest();return 0;}
    if(argc!=2)return 2;
    std::ifstream input(argv[1]);std::string kind,dec;u64 f,e,h,div,fbar,cap;
    Solver solver(50010);u64 cases=0;
    while(input>>kind>>f>>e>>h>>div>>fbar>>cap>>dec){
        auto target=number(dec);
        if(cap>2100000 || sixth(cap)>target || sixth(cap+1)<=target)throw std::runtime_error("sixth-root bound");
        Stats c;auto hit=solver.solve(fbar,cap,target,c);
        std::cout<<kind<<" "<<f<<" "<<e<<" "<<h<<" "<<div<<" "<<(hit?"FOUND":"NONE")
                 <<" "<<c.sep<<" "<<c.joint<<" "<<c.triple;
        if(hit)for(auto x:*hit)std::cout<<" "<<x*div;
        std::cout<<"\n";++cases;
        if(hit)return 0;
    }
    if(!input.eof())throw std::runtime_error("malformed input");
    std::cout<<"COMPLETE "<<cases<<"\n";
}
