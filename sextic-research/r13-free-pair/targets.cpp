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
struct Filter{unsigned p,m;std::array<std::vector<bool>,6> good;};
std::vector<Filter> filters(){
  std::vector<Filter> result;
  for(unsigned p=2;p<400;p++){
    bool prime=true;for(unsigned d=2;d*d<=p;d++)if(p%d==0)prime=false;
    if(!prime||(p>3&&p%4==1))continue;
    unsigned m=p==2?8:p==3?9:p;
    Filter f{p,m,{}};for(auto &r:f.good)r.resize(m);
    // For odd p=3 mod4 the sum cannot vanish on a primitive pair.
    // At p=2 its valuation is at most one; a representative modulo 16
    // determines the leading odd unit modulo 8.
    unsigned prec=p==2?16:m;
    for(unsigned a=0;a<prec;a++)for(unsigned b=0;b<prec;b++){
      if(a%p==0&&b%p==0)continue;
      auto s=sixth(a)+sixth(b);unsigned e=0;
      while(s%p==0){s/=p;++e;}
      assert(e<6);f.good[e][s%m]=true;
    }
    result.push_back(std::move(f));
  }
  return result;
}
std::vector<unsigned> bases(unsigned f,const Roots& roots){
  std::vector<unsigned> r;
  for(auto a:roots.residues){
    u64 b=(a*f)%roots.modulus;
    for(u64 j=b?b:roots.modulus;j<f;j+=roots.modulus)r.push_back(j);
  }
  return r;
}
int main(int argc,char**argv){
  if(argc!=3&&argc!=4)return 2;
  bool all=argc==4&&std::string(argv[3])=="all";
  unsigned lo=std::stoul(argv[1]),hi=std::stoul(argv[2]);
  assert(lo&&lo<=hi&&hi<=1000000);
  std::array<Roots,8> wheel;for(int i=0;i<8;i++)wheel[i]=build(i);
  std::vector<wide> pow6(hi+1);for(unsigned i=1;i<=hi;i++)pow6[i]=sixth(i);
  auto masks=filters();
  std::vector<std::array<int,3>> assignments={{7,0,0},{1,6,0},{2,5,0},{4,3,0},{1,2,4}};
  if(all){
    assignments.clear();
    for(int s=0;s<8;s++)for(int t=s;t<8;t++)for(int u=t;u<8;u++)
      if(!(s&t)&&!(s&u)&&!(t&u))assignments.push_back({s,t,u});
  }
  std::vector<u64> before(assignments.size()),after(assignments.size());
  for(unsigned f=lo;f<=hi;f++){
    if(std::gcd(f,42u)>1)continue;
    std::array<std::vector<unsigned>,8> avail;
    for(int m=0;m<8;m++)avail[m]=bases(f,wheel[m]);
    for(size_t i=0;i<assignments.size();i++){
      auto [s,t,u]=assignments[i];
      int assigned=s|t|u;
      auto div=sixth((assigned&1?2:1)*(assigned&2?3:1)*(assigned&4?7:1));
      for(auto a:avail[s])for(auto b:avail[t]){
        if(s==t&&a>b)continue;
        auto sum=pow6[a]+pow6[b];if(sum>=pow6[f])continue;
        auto g=std::gcd(std::gcd(f,a),b);
        for(auto c:avail[u]){
          if((t==u&&b>c)||sum+pow6[c]>=pow6[f]||std::gcd(g,c)!=1)continue;
          ++before[i];auto delta=pow6[f]-sum-pow6[c];assert(delta%div==0);auto n=delta/div;
          bool keep=true;
          for(const auto &loc:masks){
            auto v=n;unsigned e=0;while(v%loc.p==0){v/=loc.p;++e;}
            if(!loc.good[e%6][v%loc.m]){keep=false;break;}
          }
          if(keep){++after[i];std::cout<<f<<" "<<a<<" "<<b<<" "<<c<<" "<<decimal(n)<<"\n";}
        }
      }
    }
  }
  for(size_t i=0;i<assignments.size();i++)std::cerr<<i<<" "<<before[i]<<" "<<after[i]<<"\n";
}
