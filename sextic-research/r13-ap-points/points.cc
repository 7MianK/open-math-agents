#include <cstdint>
#include <iostream>
#include <numeric>
#include <cassert>
#include <set>
#include <vector>
#include <array>
#include <gmpxx.h>
using I=std::int64_t;
constexpr std::array<int,10> ps{5,7,11,13,17,19,23,29,31,37};
struct Mask{int p;std::vector<std::vector<char>> tbl;
Mask(int p,int m):p(p),tbl(p,std::vector<char>(p*p)){
 std::set<int> sq;for(int x=0;x<p;x++)sq.insert(x*x%p);
 for(int n=0;n<p;n++){
   if(n==0){for(auto &z:tbl[n])z=1;continue;}
   for(int a=0;a<p;a++)for(int b=0;b<p;b++){
     I s=b*(m*a*a*a+30*a*a*b+30*a*b*b+(5-m)*b*b*b);
     tbl[n][a*p+b]=sq.count(s*n%p);
   }
 }
}};
int main(){
 std::array<std::vector<Mask>,2> masks;for(int m=2;m<=3;m++)for(int p:ps)masks[m-2].emplace_back(p,m);
 std::array<const char*,ps.size()> tab;
 I a,b,da,db,k,total=0,exact=0,controls=0; int idx=-1,m=0;
 mpz_class n,q,w; char c;
 while(std::cin>>c){
  if(c=='N'){
   std::cin>>idx>>m>>n;for(size_t j=0;j<ps.size();j++)tab[j]=masks[m-2][j].tbl[mpz_fdiv_ui(n.get_mpz_t(),ps[j])].data();
   continue;
  }
  assert(c=='L');std::cin>>a>>b>>da>>db>>k;
  if(idx<3821)total+=k;
  for(I i=0;i<k;i++,a+=da,b+=db){
    bool ok=true;
    for(size_t j=0;j<ps.size();j++){
      auto p=ps[j];int t=a%p;if(t<0)t+=p;
      if(!tab[j][t*p+b%p]){ok=false;break;}
    }
    if(!ok||std::gcd(a,b)!=1)continue;
    if(idx<3821)exact++;
    mpz_class A=a,B=b;
    q=B*(m*A*A*A+30*A*A*B+30*A*B*B+(5-m)*B*B*B);
    if(q<=0||!mpz_divisible_p(q.get_mpz_t(),n.get_mpz_t()))continue;
    mpz_divexact(q.get_mpz_t(),q.get_mpz_t(),n.get_mpz_t());
    if(!mpz_perfect_square_p(q.get_mpz_t()))continue;
    mpz_sqrt(w.get_mpz_t(),q.get_mpz_t());
    if(idx>=3821)controls++;
    std::cout<<idx<<" "<<m<<" "<<a<<" "<<b<<" "<<w<<"\n";
  }
 }
 std::cerr<<"real target vectors "<<total<<" primitive exact checks "<<exact<<" positive control points "<<controls<<"\n";
 assert(controls>0);
}
