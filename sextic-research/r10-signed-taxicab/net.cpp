#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>
using L=int64_t;
using U=unsigned __int128;
struct Screen{int m;std::vector<unsigned char> ok;std::vector<int> sixth;explicit Screen(int q):m(q),ok(q),sixth(q){for(L i=0;i<q;i++){L s=i*i%q*i%q;sixth[i]=s*s%q;}for(int a:sixth)for(int b:sixth)ok[(a+b)%q]=true;}bool permits(const std::array<L,4>& t) const {int v=3*m+sixth[t[3]%m];for(int j=0;j<3;j++)v-=sixth[t[j]%m];return ok[v%m];}};
int main(int argc,char **argv){
 int boundH=std::atoi(argv[1]), boundW=std::atoi(argv[2]);
 std::vector<Screen> tests;for(int m:{64,729,343,19,31,43,67,79,103,127,139,151,163,199,223,271,283,307,331})tests.emplace_back(m);
 long long positive=0,live=0,maxval=0;
 for(L m=2;m<=boundH;m++)for(L n=1;n<m;n++){
  if(std::gcd(m,n)>1)continue;L m3=m*m*m,n3=n*n*n,m6=m3*m3,n6=n3*n3;
  for(L s=1;s<=boundW/2;s++)for(L r=2*s+1;r<=boundW;r++){
   if(std::gcd(s,r)>1)continue;
   L k=3*m6*r*r, l=(m6-n6)*s*s,e=6*n3*m3*r*s,j=6*m6*r*s;
   std::array<L,4> z={m*(k+l-e),n*(k-l+j),n*(k-l-j),m*(k+l+e)};
   if(*std::min_element(z.begin(),z.end())<=0 || z[3]<=*std::max_element(z.begin(),z.begin()+3))continue;
   L g=std::gcd(std::gcd(z[0],z[1]),std::gcd(z[2],z[3]));for(L &u:z)u/=g;positive++;
   bool pass=true;for(auto &test:tests)if(!test.permits(z)){pass=false;break;}
   if(pass){live++;std::cout<<n<<" "<<m<<" "<<r<<" "<<s;for(auto u:z)std::cout<<" "<<u;std::cout<<"\n";}
  }
 }
 std::cerr<<"real-order candidates="<<positive<<" residue survivors="<<live<<"\n";
}
