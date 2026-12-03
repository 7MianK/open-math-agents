#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>
using U=unsigned __int128;
int main(int argc,char**argv){
 const int H=std::atoi(argv[1]);
 const int D[]={1,2,3,7,11,19,43,67,163};
 const int MOD=64*7*9*5;
 std::vector<unsigned> masks(MOD);
 for(int i=0;i<MOD;i++) for(unsigned j=0;j<9;j++) masks[(1LL*D[j]*i*i)%MOD]|=1<<j;
 std::vector<uint64_t> cube(H+1); std::vector<U> twice(H+1);
 for(int z=1;z<=H;z++){cube[z]=uint64_t(z)*z*z;twice[z]=2*U(cube[z])*cube[z];}
 for(int x=1;x<=H;x++)for(int y=x;y<=H;y++){
  auto a=cube[x]+cube[y];U aa=U(a)*a;int g=std::gcd(x,y);
  for(int z=1;z<=H;z++){
   U f=aa+twice[z]; unsigned mask=masks[uint64_t(f%MOD)];
   if(!mask||std::gcd(g,z)!=1)continue;
   while(mask){unsigned j=__builtin_ctz(mask);mask&=mask-1;
    auto r=uint64_t(std::sqrt((long double)f/D[j])+0.5L);
    if(U(r)*r*D[j]==f)std::cout<<D[j]<<" "<<x<<" "<<y<<" "<<z<<" "<<r<<"\n";
   }
  }
 }
}
