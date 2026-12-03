#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <set>
#include <unordered_map>
#include <vector>
using U=uint64_t;using W=__uint128_t;
using std::vector;
U primes[]={13,19,31,37,43,61,67,73,79,97};
struct Row{U f,a,b;W r;};
W six(U n){W w=W(n)*n*n;return w*w;}
W H(U x,U y){return six(y-x)+six(y)+six(y+x);}
W gcdw(W a,W b){while(b){W t=a%b;a=b;b=t;}return a;}
W number(std::string s){W z=0;for(char c:s)z=z*10+c-'0';return z;}
std::string fmt(W n){if(!n)return "0";std::string s;while(n){s+=char('0'+n%10);n/=10;}std::reverse(s.begin(),s.end());return s;}
U sixthroot(W v){U k=std::pow((long double)v,1.L/6);while(six(k)>v)--k;while(six(k+1)<=v)++k;return six(k)==v?k:0;}
U modpow(U x,U e,U p){U z=1;while(e){if(e&1)z=z*x%p;x=x*x%p;e>>=1;}return z;}
vector<vector<U>> tab;
U sig(W n){U z=0;for(size_t k=0;k<10;k++){U p=primes[k],e=0;W t=n;U rem=t%p;while(!rem){t/=p;e++;rem=t%p;}z=(z<<6)+6*(e%6)+tab[k][rem];}return z;}
int main(int argc,char** argv){
 assert(argc>=3);U cap=std::stoull(argv[1]);std::unordered_multimap<U,Row> known;
 for(U p:primes){std::set<U> vals;vector<U> t(p);for(U i=1;i<p;i++)vals.insert(modpow(i,(p-1)/6,p));assert(vals.size()==6);
 for(U i=1;i<p;i++)t[i]=std::distance(vals.begin(),vals.find(modpow(i,(p-1)/6,p)));
 tab.push_back(t);}
 for(int i=2;i<argc;i++){std::ifstream f(argv[i]);assert(f);U F,A,B;std::string R;
 while(f>>F>>A>>B>>R){W n=number(R);known.emplace(sig(n),Row{F,A,B,n});}}
 W oddr=H(15473,42459)/six(43),evenr=six(2)*H(1,8346)/six(5);
 assert(oddr==number("6967932796229830049") && oddr*six(43)==H(15473,42459));
 assert(evenr==number("64889073507831674762")*64 && evenr*six(5)==six(2)*H(1,8346));
 for(auto s:{Row{0,15473,42459,oddr},Row{0,1,8346,evenr}})known.emplace(sig(s.r),s);
 U shapes=0,cand=0,hits=0,controls=0;
 auto test=[&](U x,U y){W h=H(x,y);auto [l,r]=known.equal_range(sig(h));for(auto it=l;it!=r;it++){
    ++cand;auto s=it->second;W g=gcdw(h,s.r);U a=sixthroot(s.r/g),b=sixthroot(h/g);if(!a||!b)continue;
    if(s.f==0){assert(s.a==x&&s.b==y);controls++;}else hits++;
    std::cout<<s.f<<" "<<s.a<<" "<<s.b<<" "<<x<<" "<<y<<" "<<a<<" "<<b<<"\n";
 }};
 for(U z=2;z<=cap;z++)for(U d=1;d<z;d++){if(std::gcd(d,z)!=1)continue;shapes++;test(d,z);}
 if(cap<42459)test(15473,42459);
 if(cap<8346)test(1,8346);
 assert(controls==2);std::cerr<<"shapes "<<shapes<<" indexedResiduals "<<known.size()-2<<" signatureCandidates "<<cand<<" true "<<hits<<" controls "<<controls<<"\n";
}
