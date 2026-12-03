#include <cassert>
#include <cmath>
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <array>
#include <vector>
#include <gmpxx.h>
using U=std::uint64_t;using I=std::int64_t;using W=__uint128_t;
constexpr std::array<int,12> primes{5,7,11,13,17,19,23,29,31,37,41,43};
U addmod(U a,U b,U p){return a>=p-b?a-(p-b):a+b;}
int main(int argc,char**argv){
 assert(argc==3);U T=std::stoull(argv[1]),B=std::stoull(argv[2]);int idx,m;
 U k,M,r,scale,tries=0,exact=0,cycles=0,found=0,controls=0;
 while(std::cin>>idx>>m>>k>>M>>r>>scale){
  std::vector<std::vector<char>> tab;
  for(U p:primes){
   std::vector<char> a(p*p);std::set<U>sq;for(U j=0;j<p;j++)sq.insert(j*j%p);
   for(U i=0;i<p;i++)for(U t=0;t<p;t++){
    U b=scale*t*t%p;
    auto C=m*i*i*i+30*i*i*b+30*i*b*b+(5-m)*b*b*b;
    a[i*p+t]=sq.count(scale*C*(k%p)%p);
   }
   tab.push_back(a);
  }
  U cap=idx<3821?T:50,bound=idx<3821?B:100;
  U limit=cap;cap=std::min(limit,U(std::sqrt((long double)bound/scale)));
  while(W(cap)*cap*scale>bound)--cap;
  while(cap<limit && W(cap+1)*(cap+1)*scale<=bound)++cap;
  auto test=[&](I a,U t){
   if(idx<3821)tries++;
   for(size_t j=0;j<primes.size();j++){
    int p=primes[j],rem=a%p;if(rem<0)rem+=p;
    if(!tab[j][rem*p+t%p])return;
   }
   if(std::gcd(U(a<0?-a:a),t*scale)!=1)return;
   if(idx<3821)exact++;
   mpz_class A=a,b=scale*t*t,q=scale*(m*A*A*A+30*A*A*b+30*A*b*b+(5-m)*b*b*b);
   if(q<=0||mpz_divisible_ui_p(q.get_mpz_t(),k)==0)return;
   mpz_divexact_ui(q.get_mpz_t(),q.get_mpz_t(),k);
   if(!mpz_perfect_square_p(q.get_mpz_t()))return;
   mpz_sqrt(q.get_mpz_t(),q.get_mpz_t());
   if(idx<3821)found++;else controls++;
   std::cout<<idx<<" "<<m<<" "<<a<<" "<<scale*t*t<<" "<<q*t<<"\n";
  };
  U rr=W(r)*scale%M;U a0=rr,d=(W(3)*rr)%M,dd=addmod(rr,rr,M);
  for(U t=1;t<=cap;t++){
   if(idx<3821)cycles++;
   if((t&262143)==1)assert(a0==W(rr)*(W(t)*t%M)%M);
   if(M>2*bound){
    if(a0<=bound)test(a0,t);
    else if(M-a0<=bound)test(-I(M-a0),t);
   }else{
    for(U a=a0;a<=bound;a+=M)test(a,t);
    for(U a=M-a0;a<=bound;a+=M)test(-I(a),t);
   }
   a0=addmod(a0,d,M);d=addmod(d,dd,M);
  }
 }
 std::cerr<<"root-denominator pairs "<<cycles<<" numerator candidates "<<tries<<" primitive exact tests "<<exact<<" target points "<<found<<" planted points "<<controls<<"\n";
 assert(controls>=4);
}
