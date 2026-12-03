#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <vector>
#include <gmpxx.h>
using I=std::int64_t;
constexpr std::array<int,9> primes{7,13,19,31,37,43,61,67,73};
I modpow(I x,int e,int p){I z=1;while(e--){z=z*x%p;}return z;}
struct Mask{
    int p;
    std::vector<std::vector<char>> tables;
    explicit Mask(int prime):p(prime),tables(p,std::vector<char>(p*p)){
        std::vector<int> powers(p);for(int i=0;i<p;i++)powers[i]=modpow(i,6,p);
        for(int n=0;n<p;n++){
            std::set<int> ok;for(int j:powers)ok.insert(j*n%p);
            for(int d=0;d<p;d++)for(int z=0;z<p;z++)
                tables[n][d*p+z]=ok.count((powers[(z-d+p)%p]+powers[z]+powers[(z+d)%p])%p);
        }
    }
};
mpz_class power(I a){mpz_class z;mpz_ui_pow_ui(z.get_mpz_t(),a,6);return z;}
int main(){
    std::vector<Mask> m;for(int p:primes)m.emplace_back(p);
    std::array<const char*,primes.size()> tab;
    I d,z,a,b,k,total=0,pre=0,primitive=0,lines=0,wins=0,control=0;int id=-2;
    char label;mpz_class n,q,h,root;
    while(std::cin>>label){
        if(label=='N'){
            std::cin>>id>>n;for(size_t j=0;j<m.size();j++){int u=mpz_fdiv_ui(n.get_mpz_t(),m[j].p);tab[j]=m[j].tables[u].data();}
            continue;
        }
        assert(label=='L');std::cin>>d>>z>>a>>b>>k;
        if(id>=0)lines++,total+=k;
        for(I i=0;i<k;i++,d+=a,z+=b){
            bool ok=true;
            for(size_t j=0;j<m.size();j++){
                int p=primes[j];
                if(!tab[j][(d%p)*p+(z%p)]){ok=false;break;}
            }
            if(!ok)continue;
            if(id>=0)pre++;
            if(std::gcd(d,z)!=1)continue;
            if(id>=0)primitive++;
            h=power(z-d)+power(z)+power(z+d);
            if(!mpz_divisible_p(h.get_mpz_t(),n.get_mpz_t()))continue;
            mpz_divexact(q.get_mpz_t(),h.get_mpz_t(),n.get_mpz_t());
            if(!mpz_root(root.get_mpz_t(),q.get_mpz_t(),6))continue;
            if(id<0)control++;else wins++;
            std::cout<<id<<" "<<d<<" "<<z<<" "<<root<<"\n";
        }
    }
    assert(control==2);
    std::cerr<<"lines "<<lines<<" lattice vectors "<<total<<" modular survivors "<<pre<<" primitive exact tests "<<primitive<<" hits "<<wins<<" controls "<<control<<"\n";
}
