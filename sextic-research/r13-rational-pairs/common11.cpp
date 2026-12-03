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
#include <tuple>
#include <map>
#include <map>
using I=unsigned;
u64 hashwide(wide a){u64 x=u64(a)^(u64(a>>64)*0x9e3779b97f4a7c15ULL);x^=x>>32;return x*0xbf58476d1ce4e5b9ULL;}
wide pow5(I n){wide z=wide(n)*n;return z*z*n;}
I max_base(wide S){
    I lo=1,hi=2;while(sixth(hi)-sixth(hi-1)<=S)hi*=2;
    while(lo+1<hi){I m=(lo+hi)/2;if(sixth(m)-sixth(m-1)<=S)lo=m;else hi=m;}
    return lo;
}
struct SmallPair{uint16_t u,v;uint8_t mask;};
struct Difference{I f,a;wide value;};
struct Plant{I left,right,f,a;wide value;};
int main(int argc,char**argv){
    assert(argc==2);I H=std::stoul(argv[1]);const I d=11,M=d*H,m=sixth(d);
    assert(H<=1000);
    std::vector<wide> small(M+1);std::vector<I> residues(M+1);
    for(I j=1;j<=M;j++){small[j]=sixth(j);residues[j]=small[j]%m;}
    std::vector<I> offsets(m+1,0);
    for(I v=1;v<=M;v++)for(I u=1;u<=v;u++){
        I a=(residues[u]+residues[v])%m;if(a)++offsets[a+1];}
    for(I i=1;i<=m;i++)offsets[i]+=offsets[i-1];
    std::vector<SmallPair> table(offsets.back());std::vector<I> next=offsets;
    for(I v=1;v<=M;v++)for(I u=1;u<=v;u++){
        I a=(residues[u]+residues[v])%m;if(!a)continue;
        I flags=0;for(I j=0;j<3;j++){I p=std::array<I,3>{2,3,7}[j];if((u%p==0)!=(v%p==0))flags|=1<<j;}
        table[next[a]++]={uint16_t(u),uint16_t(v),uint8_t(flags)};
    }
    std::vector<Plant> plants;std::ifstream ctrl("common11-control-input.txt");assert(ctrl);
    I ul,vl,ur,vr,left,right,f,a;std::string value;
    while(ctrl>>left>>right>>f>>a>>ul>>vl>>ur>>vr>>value)plants.push_back({left,right,f,a,readnum(value)});
    assert(plants.size()==2);
    std::array<Roots,8>wheel;for(I j=0;j<8;j++)wheel[j]=build(j);
    for(I l=0;l<8;l++)for(I r=l;r<8;r++){
        if(l&r)continue;I am=7^l^r;
        auto scale=[](I mask){I q=(mask&1?2:1)*(mask&2?3:1)*(mask&4?7:1);return sixth(42/q);};
        wide l6=scale(l),r6=scale(r),cap=(l6+r6)*2*sixth(H);
        I ub=max_base(cap);const auto&wa=wheel[am];
        std::unordered_multimap<u64,Difference> wanted;
        std::vector<u64> bits((keymask+1)/64);
        auto add=[&](wide value,I f,I a){auto h=hashwide(value);bits[(h&keymask)>>6]|=u64(1)<<(h&63);wanted.emplace(h,Difference{f,a,value});};
        for(I f=2;f<=ub;f++){
            if(std::gcd(f,42u)>1)continue;wide pw=sixth(f),gap=cap/pow5(f);
            I low=gap>=f?1:f-I(gap);
            for(auto z:wa.residues){
                auto root=z*f%wa.modulus;
                for(u64 a=low+(root+wa.modulus-low%wa.modulus)%wa.modulus;a<f;a+=wa.modulus){
                    auto S=pw-sixth(a);if(S<=cap)add(S*m,f,a);}
            }
        }
        auto real=wanted.size();
        for(auto &z:plants)if(z.left==l&&z.right==r)add(z.value,z.f,z.a);
        u64 matched=0,truepoints=0,controls=0;
        I ratio=(m-u64(l6%m))*inverse(r6%m,m)%m;
        if(wanted.size())for(I k=1;k<m;k++){
            I h=u64(k)*ratio%m;
            if(offsets[h]==offsets[h+1]||offsets[k]==offsets[k+1])continue;
            for(I i=offsets[k];i<offsets[k+1];i++){
                SmallPair x=table[i];if((x.mask&l)!=l)continue;wide a=l6*(small[x.u]+small[x.v]);
                for(I j=offsets[h];j<offsets[h+1];j++){
                    if(l==r&&j<i)continue;SmallPair y=table[j];if((y.mask&r)!=r)continue;
                    auto S=a+r6*(small[y.u]+small[y.v]);matched++;
                    auto H=hashwide(S);if(!(bits[(H&keymask)>>6]>>(H&63)&1))continue;
                    auto [f,end]=wanted.equal_range(H);
                    for(;f!=end;++f)if(f->second.value==S){
                        bool actual=(sixth(f->second.f)-sixth(f->second.a))*m==S;
                        std::cout<<(actual?"solution":"control")<<" "<<f->second.f<<" "<<f->second.a<<" "<<l<<" "<<r<<" "<<x.u<<" "<<x.v<<" "<<y.u<<" "<<y.v<<" "<<d<<std::endl;
                        if(actual)truepoints++;else controls++;
                    }
                }
            }
        }
        std::cerr<<am<<" "<<l<<" "<<r<<" "<<ub<<" "<<real<<" "<<matched<<" "<<truepoints<<" "<<controls<<std::endl;
    }
}
