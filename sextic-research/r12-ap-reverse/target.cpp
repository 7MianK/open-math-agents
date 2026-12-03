// Bucket complementary sixth powers and retain locally compatible progression twists.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <numeric>
#include <set>
#include <vector>
using U=std::uint64_t;
using W=__uint128_t;
W sixth(U x){W sq=W(x)*x;return sq*sq*sq;}
struct Local{int p,m;std::set<std::pair<int,int>> image;};
std::vector<Local> masks(){
    std::vector<Local> all;
    for(int p=2;p<=313;++p){
        bool prime=true;
        for(int j=2;j*j<=p;++j)if(p%j==0)prime=false;
        if(!prime)continue;
        const int mod=p==2?16:p==3?27:p;
        Local loc{p,p==2?8:p==3?9:p,{}};
        bool hasroot=false;
        for(int i=0;i<mod;i++)for(int j=0;j<mod;j++){
            if(i%p==0 && j%p==0)continue;
            W h=sixth(i>j?i-j:j-i)+sixth(i)+sixth(i+j);
            int e=0;
            while(h%p==0){h/=p;e++;}
            if(e&&p>=5)hasroot=true;
            loc.image.emplace(e%6,int(h%loc.m));
        }
        if(!hasroot)all.push_back(std::move(loc));
    }
    return all;
}
std::string num(W n){std::string s;do{s+=char(48+n%10);n/=10;}while(n);std::reverse(s.begin(),s.end());return s;}
int main(int argc,char**argv){
    assert(argc==2);
    const U cap=std::stoull(argv[1]);assert(cap<=1000000);
    const U seven=sixth(7), other=sixth(3);
    std::vector<std::vector<U>> as(seven),bs(other);
    std::vector<W> powers(cap+1);
    for(U x=1;x<=cap;++x){
        powers[x]=sixth(x);
        if(x%7)as[powers[x]%seven].push_back(x);
        else bs[powers[x]%other].push_back(x);
    }
    auto all=masks();
    U counts[2]={0,0},nonadd[2]={0,0},kept[2]={0,0};
    for(U f=2;f<=cap;++f){
        if(std::gcd(f,U(42))!=1)continue;
        for(U a:as[powers[f]%seven]){
            if(a>=f)break;
            W d=powers[f]-powers[a];
            for(U b:bs[d%other]){
                if(powers[b]>=d)break;
                if(std::gcd(std::gcd(f,a),b)!=1)continue;
                if(a%2 && b%2)continue;
                const bool oddscale = !(a%2 || b%2);
                if(!oddscale && (d-powers[b])%64)continue;
                assert((d-powers[b])%sixth(21)==0);
                W r=(d-powers[b])/sixth(21);
                counts[oddscale]++;if(f!=a+b)nonadd[oddscale]++;
                bool valid=true;
                for(const auto &l:all){
                    W z=r;int e=0;while(z%l.p==0){z/=l.p;e++;}
                    if(!l.image.count({e%6,int(z%l.m)})){valid=false;break;}
                }
                if(valid){kept[oddscale]++;std::cout<<f<<" "<<a<<" "<<b<<" "<<num(r)<<"\n";}
            }
        }
    }
    for(int i=0;i<2;i++)std::cerr<<"lambda parity "<<i<<" total "<<counts[i]<<" nonadd "<<nonadd[i]<<" kept "<<kept[i]<<"\n";
}
