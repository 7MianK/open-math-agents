#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
#include <gmpxx.h>
using I=std::int64_t;
constexpr std::array<int,13> primes{7,13,19,31,37,43,61,67,73,79,97,103,109};
int residue(I a,int p){int b=a%p;return b<0?b+p:b;}
struct Sieve {
    int p; std::vector<char> table;
    Sieve(int p,mpz_class N):p(p),table(p*p){
        int n=mpz_fdiv_ui(N.get_mpz_t(),p);std::vector<char> cubes(p);
        for(I k=0;k<p;k++)cubes[n*k*k*k%p]=1;
        for(I a=0;a<p;a++)for(I b=0;b<p;b++){
            int f=(2*a*a*a+30*a*a*b+30*a*b*b+3*b*b*b)%p;
            table[a*p+b]=cubes[f];}
    }
    bool accepts(I a,I b)const{return table[residue(a,p)*p+residue(b,p)];}
};
int main(){
    mpz_class n;I i=-1,u,v,du,dv,cnt,total=0,exact=0,hit=0;
    std::vector<Sieve> filters;char tag;bool c1=false,c2=false;
    while(std::cin>>tag){
        if(tag=='N'){std::cin>>i>>n;filters.clear();for(int p:primes)filters.emplace_back(p,n);continue;}
        assert(tag=='L');std::cin>>u>>v>>du>>dv>>cnt;if(i>=0)total+=cnt;
        for(I k=0;k<cnt;k++,u+=du,v+=dv){
            bool ok=true;for(const auto&f:filters){if(!f.accepts(u,v)){ok=false;break;}}
            if(!ok||std::gcd(u,v)!=1)continue;
            if(i>=0)exact++;
            mpz_class a=u,b=v,F=2*a*a*a+30*a*a*b+30*a*b*b+3*b*b*b;
            if(!mpz_divisible_p(F.get_mpz_t(),n.get_mpz_t()))continue;
            mpz_class q=F/n,h;bool neg=q<0;if(neg)q=-q;
            if(!mpz_root(h.get_mpz_t(),q.get_mpz_t(),3))continue;
            if(neg)h=-h;std::cout<<i<<" "<<u<<" "<<v<<" "<<h<<"\n";
            if(i==45)hit++;if(i==-1&&u==1&&v==1&&h==1)c1=true;
            if(i==-2&&u==-37&&v==8&&h==5)c2=true;
        }
    }
    assert(c1&&c2);std::cerr<<"vectors "<<total<<", primitive exact tests "<<exact<<", hits "<<hit<<", controls 2\n";
}
