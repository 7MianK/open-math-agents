#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <gmpxx.h>
#include <iostream>
#include <numeric>
#include <vector>
using I=__int128_t;using L=std::int64_t;
struct V{I x,y;};
I dot(V a,V b){return a.x*b.x+a.y*b.y;}
I det(V a,V b){return a.x*b.y-a.y*b.x;}
I fl(I x,I y){assert(y>0);return x>=0?x/y:-((-x+y-1)/y);}
I ce(I x,I y){return -fl(-x,y);}
std::pair<V,V> reduced(V a,V b) {
    while(true){
        if(dot(a,a)>dot(b,b))std::swap(a,b);
        I q=fl(2*dot(b,a)+dot(a,a),2*dot(a,a));if(!q)break;
        b={b.x-q*a.x,b.y-q*a.y};
    }
    if(det(a,b)<0)b={-b.x,-b.y};
    return {a,b};
}
std::uint64_t mod6(std::uint64_t n,std::uint64_t m){
    std::uint64_t u=1;for(int i=0;i<6;i++)u=(I(u)*n)%m;return u;
}
std::vector<L> roots(L& M){
    M=1;std::vector<L> out{0};
    for(L m:{128,729,117649}){
        std::vector<L> rs,r;
        for(L x=1;x<m;x++)if(mod6(x,m)==1)rs.push_back(x);
        L inv=1;while((M*inv)%m!=1)++inv;
        for(L a:out)for(L c:rs)r.push_back(a+M*((c+m-a%m)*inv%m));
        M*=m;out=std::move(r);
    }
    assert(out.size()==144);return out;
}
struct Filter{unsigned p,m;std::vector<std::vector<bool>> good;};
std::vector<Filter> filters(){
    std::vector<Filter> all;
    for(unsigned p=2;p<400;p++){
        bool prime=true;for(unsigned j=2;j*j<=p;j++)if(p%j==0)prime=false;
        if(!prime||(p>3 && p%4==1))continue;
        unsigned m=p==2?8:p==3?9:p; Filter t{p,m,std::vector<std::vector<bool>>(6,std::vector<bool>(m))};
        unsigned prec=p==2?16:m;
        for(unsigned a=0;a<prec;a++)for(unsigned b=0;b<prec;b++){
            if(a%p==0&&b%p==0)continue;
            auto v=mod6(a,prec)+mod6(b,prec);unsigned e=0;
            if(p==2 && v%16==2){t.good[1][1]=true;continue;}
            if(p==2 && v%16==10){t.good[1][5]=true;continue;}
            assert(v%p);t.good[e][v%m]=true;
        }
        all.push_back(t);
    }
    return all;
}
bool local(const mpz_class& n,const std::vector<Filter>& fs){
    for(const auto& f:fs){
        auto val=mpz_fdiv_ui(n.get_mpz_t(),f.m);
        if(val%f.p){if(!f.good[0][val])return false;continue;}
        mpz_class u;auto exp=mpz_remove(u.get_mpz_t(),n.get_mpz_t(),mpz_class(f.p).get_mpz_t());
        if(!f.good[exp%6][mpz_fdiv_ui(u.get_mpz_t(),f.m)])return false;
    }
    return true;
}
mpz_class sixth(L n){mpz_class v(n);mpz_pow_ui(v.get_mpz_t(),v.get_mpz_t(),6);return v;}
int main(int argc,char**argv){
    if(argc!=3)return 2;L low=std::stoll(argv[1]),hi=std::stoll(argv[2]),M;
    assert(1<=low&&low<=hi&&hi<=1000000000);
    auto rs=roots(M);auto fs=filters();L eligible=0,primitive=0,passed=0;
    for(auto r:rs){
        auto [a,b]=reduced({1,r},{0,M});
        I j1=-a.y*hi,j2=(a.x-a.y)*hi;
        I jlo=ce(std::min({I(0),j1,j2}),M),jhi=fl(std::max({I(0),j1,j2}),M);
        for(I j=jlo;j<=jhi;j++){
            I l=-(I(1)<<90),h=-l;
            auto ge=[&](I c,I rhs){
                if(c>0)l=std::max(l,ce(rhs,c));else if(c<0)h=std::min(h,fl(-rhs,-c));else if(rhs>0)l=h+1;
            };
            ge(a.x,low-j*b.x);ge(-a.x,j*b.x-hi);ge(a.y,1-j*b.y);ge(a.x-a.y,1-j*(b.x-b.y));
            if(l>h)continue;
            for(I i=l;i<=h;i++){
                L f=i*a.x+j*b.x,e=i*a.y+j*b.y;
                assert(f>=low&&f<=hi&&e>0&&e<f);
                if(std::gcd(f,42L)!=1)continue;
                ++eligible;if(std::gcd(f,e)!=1)continue;++primitive;
                auto v=sixth(f);v-=sixth(e);assert(mpz_divisible_ui_p(v.get_mpz_t(),M));
                mpz_divexact_ui(v.get_mpz_t(),v.get_mpz_t(),M);
                if(!local(v,fs))continue;
                std::cout<<f<<" "<<e<<" 0 0 "<<v<<"\n";++passed;
            }
        }
    }
    std::cerr<<low<<" "<<hi<<" eligible "<<eligible<<" primitive "<<primitive<<" passed "<<passed<<"\n";
}
