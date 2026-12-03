// Search D^3=2G(i,j), using exact integer arithmetic in the three reduced lattices.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <vector>
using I=__int128; using U=std::uint64_t; using Co=std::array<long long,4>;
int mod(long long x,int p){int t=x%p;return t<0?t+p:t;}
I eval(const Co& c,I x,I y){return 2*(((c[0]*x+c[1]*y)*x+c[2]*y*y)*x+c[3]*y*y*y);}
struct Filter{int p;std::vector<U> mask; explicit Filter(int prime,const Co& c):p(prime),mask(p*p){
 std::vector<bool>cube(p);for(int x=0;x<p;x++)cube[(U(x)*x*x)%p]=true;
 for(int y=0;y<p;y++){
   std::vector<bool>ok(p);for(int x=0;x<p;x++)ok[x]=cube[mod((long long)(eval(c,x,y)%p),p)];
   for(int x=0;x<p;x++){U s=0;for(int k=0;k<64;k++)if(ok[(x+k)%p])s|=U(1)<<k;mask[y*p+x]=s;}
 }
}};
int main(int argc,char**argv){assert(argc==3);const int h=std::atoi(argv[2]);assert(0<h&&h<=100000);std::ifstream file(argv[1]);long long u,v,r,s;Co c;
 while(file>>u>>v>>r>>s>>c[0]>>c[1]>>c[2]>>c[3]){
   std::vector<Filter> test;for(int p:{9,7,13,19,31,37,43,61,67,73,79,97,103,109,127,139,151,157,163,181,193,199,211,223,229,241})test.emplace_back(p,c);
   U cnt=0,hit=0;
   for(int j=0;j<=h;j++)for(int start=-h;start<=h;start+=64){
     U bits=~U(0);for(auto const&t:test){bits&=t.mask[(j%t.p)*t.p+mod(start,t.p)];if(!bits)break;}
     while(bits){int i=start+__builtin_ctzll(bits);bits&=bits-1;if(i>h||std::gcd(i,j)!=1)continue;++cnt;
       I n=eval(c,i,j);bool neg=n<0;if(neg)n=-n;long long d=std::cbrt((long double)n);
       while(I(d)*d*d>n)--d;while(I(d+1)*(d+1)*(d+1)<=n)++d;
       if(I(d)*d*d==n){std::cout<<"witness "<<i<<' '<<j<<' '<<(neg?-d:d)<<'\n';++hit;}
     }
   }
   std::cout<<"model "<<u<<" bound "<<h<<" exact tests "<<cnt<<" hits "<<hit<<std::endl;
 }
}
