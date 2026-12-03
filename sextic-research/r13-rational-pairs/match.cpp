#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
using u64=std::uint64_t;
using wide=__uint128_t;
wide sixth(u64 v){wide s=wide(v)*v*v;return s*s;}
std::string decimal(wide n){
  std::string out;
  do{out.push_back(char('0'+n%10));n/=10;}while(n);
  std::reverse(out.begin(),out.end());return out;
}
struct Roots{u64 modulus=1;std::vector<u64> residues{0};};
u64 inverse(u64 a,u64 m){
  std::int64_t t=0,next=1,r=m,s=a%m;
  while(s){auto q=r/s,nt=t-q*next,nr=r-q*s;t=next;next=nt;r=s;s=nr;}
  assert(r==1);return (t+std::int64_t(m))%m;
}
Roots build(int mask){
  Roots ret;
  for(int i=0;i<3;i++){
    int p=std::array<int,3>{2,3,7}[i];bool exc=mask&(1<<i);
    u64 m=exc?u64(sixth(p)):p;
    std::vector<u64> local;
    if(exc){for(u64 a=1;a<m;a++)if(sixth(a)%m==1)local.push_back(a);}
    else local.push_back(0);
    u64 inv=inverse(ret.modulus,m);
    std::vector<u64> joined;
    for(auto a:ret.residues)for(auto b:local){
      joined.push_back(a+ret.modulus*((b+m-a%m)*inv%m));
    }
    ret.modulus*=m;ret.residues=std::move(joined);
  }
  return ret;
}
std::vector<unsigned> bases(unsigned f,const Roots& roots){
  std::vector<unsigned> r;
  for(auto a:roots.residues){
    u64 b=(a*f)%roots.modulus;
    for(u64 j=b?b:roots.modulus;j<f;j+=roots.modulus)r.push_back(j);
  }
  return r;
}
#include <fstream>
#include <unordered_map>
#include <limits>
constexpr unsigned keybits=23;
constexpr u64 keymask=(u64(1)<<keybits)-1;
wide readnum(const std::string&s){wide n=0;for(char c:s){assert(c>='0'&&c<='9');n=10*n+c-'0';}return n;}
struct Record{wide n;unsigned u,v,d;};
struct Item{unsigned base;u64 low;};
int main(int argc,char**argv){
    if(argc!=4&&argc!=5)return 2;
    unsigned lo=std::stoul(argv[1]),hi=std::stoul(argv[2]);bool planted=argc==5&&std::string(argv[4])=="control";
    assert(lo<=hi && hi<=168000);
    std::ifstream in(argv[3]);assert(in);std::string ns;unsigned u,v,d;
    const wide scale=sixth(42);
    std::unordered_multimap<u64,Record> exact;
    std::vector<u64> bitset((keymask+1)/64);
    while(in>>ns>>u>>v>>d){
        auto n=readnum(ns);assert(n*sixth(d)==sixth(u)+sixth(v));
        assert(std::gcd(d,std::gcd(u,v))==1);
        const u64 key=u64((scale>>6)*n);
        bitset[(key&keymask)>>6]|=u64(1)<<(key&63);
        exact.emplace(key,Record{n,u,v,d});
    }
    assert(exact.size()==22302);
    std::array<Roots,8> wheel;for(int i=0;i<8;i++)wheel[i]=build(i);
    std::vector<wide> powers(hi+1);for(unsigned i=0;i<=hi;i++)powers[i]=sixth(i);
    const std::array<std::array<int,3>,5> assign={{{7,0,0},{1,6,0},{2,5,0},{4,3,0},{1,2,4}}};
    std::array<u64,5> count{}, candidates{};u64 nominal=0,matched=0,controls=0;
    for(unsigned f=lo;f<=hi;f++){
        if(std::gcd(f,42u)>1)continue;
        std::array<std::vector<Item>,8> available;
        for(int m=0;m<8;m++){
            auto bs=bases(f,wheel[m]);
            for(auto x:bs) available[m].push_back({x,u64(powers[x]>>6)});
        }
        wide target=planted?sixth(1316)+sixth(4155)+sixth(1806)+scale*164634913:powers[f];
        const u64 baseKey=u64(target>>6);
        for(unsigned j=0;j<5;j++){
            auto [s,t,w]=assign[j];
            for(auto a:available[s])for(auto b:available[t]){
                const u64 key2=baseKey-a.low-b.low;
                const auto &last=available[w];
                const auto offset=(t==w)?std::lower_bound(last.begin(),last.end(),b.base,
                            [](Item h,unsigned x){return h.base<x;}):last.begin();
                count[j]+=last.end()-offset;
                for(auto i=offset;i!=last.end();++i){
                    const u64 key=key2-i->low;
                    if(!(bitset[(key&keymask)>>6]&(u64(1)<<(key&63))))continue;
                    candidates[j]++;
                    auto [begin,end]=exact.equal_range(key);
                    for(auto it=begin;it!=end;++it){
                        nominal++;
                        const auto &r=it->second;unsigned c=i->base;
                        if(powers[a.base]+powers[b.base]+powers[c]+scale*r.n!=target)continue;
                        if(std::gcd(std::gcd(f,a.base),std::gcd(b.base,c))!=1)continue;
                        std::cout<<(planted?"control":"solution")<<" "<<f<<" "<<a.base<<" "<<b.base<<" "<<c<<" "<<decimal(r.n)<<" "<<r.u<<" "<<r.v<<" "<<r.d<<std::endl;
                        matched++;if(planted&&f==4475&&r.n==164634913)controls++;
                    }
                }
            }
        }
    }
    for(unsigned j=0;j<5;j++)std::cerr<<j<<" "<<count[j]<<" "<<candidates[j]<<"\n";
    std::cerr<<"full-key hits "<<nominal<<" verified "<<matched<<"\n";
    if(planted)assert(controls==1);
}
