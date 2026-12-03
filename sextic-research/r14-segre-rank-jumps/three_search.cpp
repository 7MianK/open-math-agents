#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <vector>
#include <gmpxx.h>
using I=std::int64_t;
constexpr std::array<int,14> ps{7,13,19,31,37,43,61,67,73,79,97,103,109,127};
int mod(I a,int p){int b=a%p;return b<0?b+p:b;}
mpz_class cube(I a){mpz_class v=a;return v*v*v;}
int main(){
    std::array<std::vector<char>,ps.size()> masks;
    char tag;mpz_class a,b,c;int i;I x,y,dx,dy,n,total=0,tests=0,hits=0;int cases=0;
    while(std::cin>>tag){
        if(tag=='N'){
            std::cin>>i>>a>>b>>c;++cases;
            for(size_t j=0;j<ps.size();j++){
                int p=ps[j];auto &m=masks[j];m.resize(p*p);
                std::vector<bool> ok(p);int k=mpz_fdiv_ui(c.get_mpz_t(),p),w=mpz_fdiv_ui(b.get_mpz_t(),p),v=mpz_fdiv_ui(a.get_mpz_t(),p);
                for(I t=0;t<p;t++)ok[k*t*t*t%p]=true;
                for(I x=0;x<p;x++)for(I y=0;y<p;y++)m[x*p+y]=ok[(v*x*x*x+w*y*y*y)%p];
            }continue;
        }
        assert(tag=='L');std::cin>>x>>y>>dx>>dy>>n;total+=n;
        for(I j=0;j<n;j++,x+=dx,y+=dy){
            bool ok=true;for(size_t k=0;k<ps.size();k++){int p=ps[k];if(!masks[k][mod(x,p)*p+mod(y,p)]){ok=false;break;}}
            if(!ok||std::gcd(x,y)!=1)continue;tests++;
            mpz_class h=a*cube(x)+b*cube(y);
            if(h%c!=0)continue;mpz_class q=h/c,k;bool neg=q<0;if(neg)q=-q;
            if(!mpz_root(k.get_mpz_t(),q.get_mpz_t(),3))continue;
            if(neg)k=-k;if(!k)continue;hits++;std::cout<<i<<" "<<x<<" "<<y<<" "<<k<<std::endl;
        }
    }
    std::cerr<<"cases "<<cases<<" vectors "<<total<<" exact "<<tests<<" points "<<hits<<std::endl;
}
