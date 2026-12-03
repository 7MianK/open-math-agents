// Exhaust the primitive positive three-cube identities that meet the 2,3,7 necessary sextic conditions.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <unordered_map>
#include <vector>
using u64=std::uint64_t;
using u32=std::uint32_t;
constexpr int Q=117649, q=343;
u64 cube(u64 x){return x*x*x;}
u64 sixth(u64 x,int mod){u64 c=cube(x%mod)%mod;return c*c%mod;}
struct Pair{int f,u;};
u64 mash(u64 k){k^=k>>30;k*=0xbf58476d1ce4e5b9ULL;k^=k>>27;k*=0x94d049bb133111ebULL;return k^(k>>31);}
int main(int argc,char**argv){
 if(argc!=3)return 2;
 int H=std::stoi(argv[1]);if(H<1||H>1500000)throw std::runtime_error("invalid bound");
 std::ofstream out(argv[2]);if(!out)throw std::runtime_error("output");
 std::vector<int> roots,opp;
 for(int i=1;i<Q;++i)if(cube(i)%Q==1)roots.push_back(i);
 for(int i=1;i<q;++i)if(cube(i)%q==q-1)opp.push_back(i);
 if(roots.size()!=3||opp.size()!=3)throw std::runtime_error("root count");
 std::unordered_multimap<u64,Pair> cand;
 std::vector<bool> bloom(1<<24);
 for(int f=2;f<=H;++f){
  if(std::gcd(f,42)!=1)continue;
  for(int r:roots){
   int start=u64(f)*r%Q;
   for(int u=start;u<f;u+=Q){
    if(u%2 && sixth(u,64)!=sixth(f,64))continue;
    if(u%3 && sixth(u,729)!=sixth(f,729))continue;
    u64 raw=cube(f)-cube(u);if(raw%Q)throw std::runtime_error("bad congruence");
    u64 key=raw/Q;cand.emplace(key,Pair{f,u});bloom[mash(key)&(bloom.size()-1)]=true;
   }
  }
 }
 u64 pairs=0, matched=0, kept=0;
 std::vector<u64> cubes(H/7+1);for(int i=1;i<=H/7;++i)cubes[i]=cube(i);
 for(int x=1;x<H/7+1;++x){
  auto scan=[&](int start,int stride){
   for(int y=start;y<=H/7;y+=stride){
    if((x%2 && y%2)||(x%3 && y%3))continue;
    ++pairs;
    u64 key=(cubes[x]+cubes[y])/q;
    if(!bloom[mash(key)&(bloom.size()-1)])continue;
    auto range=cand.equal_range(key);
    for(auto it=range.first;it!=range.second;++it){
     ++matched;
     int f=it->second.f,u=it->second.u,b=7*x,c=7*y;
     if(cube(f)!=cube(u)+cube(b)+cube(c))throw std::runtime_error("cube identity");
     if(std::gcd(std::gcd(u,b),c)!=1)continue;
     bool pass=true;
     for(auto p:{2,3}){
      if((u%p!=0)+(b%p!=0)+(c%p!=0)!=1){pass=false;break;}
      int t=u%p?u:(b%p?b:c),m=p==2?64:729;
      if(sixth(t,m)!=sixth(f,m)){pass=false;break;}
     }
     if(pass){++kept;out<<f<<" "<<u<<" "<<b<<" "<<c<<"\n";}
    }
   }
  };
  if(x%7==0)scan(x,7);
  else for(int a:opp){
   int r=x*a%q;
   scan(x+(r-x%q+q)%q,q);
  }
 }
 std::cout<<"F_bound "<<H<<" candidate_F_U "<<cand.size()<<" pairs_b_c "<<pairs<<" matches "<<matched<<" primitive_rows "<<kept<<"\n";
}
