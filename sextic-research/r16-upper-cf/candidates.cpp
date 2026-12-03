#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <gmpxx.h>
#include <iostream>
#include <numeric>
#include <vector>
using U=unsigned long;
mpz_class sixth(U x){mpz_class a=x,n;mpz_pow_ui(n.get_mpz_t(),a.get_mpz_t(),6);return n;}
struct Low{int p,m;std::vector<U> sixth;};
std::array<Low,3> low;
void setup(){int i=0;for(unsigned p:{2U,3U,7U}){int m=1;for(int j=0;j<6;++j)m*=p;Low l{int(p),m,{}};for(int v=0;v<m;++v){U w=U(v)*v%m*v%m;l.sixth.push_back(w*w%m);}low[i++]=std::move(l);}}
struct BinaryLocal{int p,q;std::vector<char> units;};
std::vector<BinaryLocal> locals;
bool prime(unsigned n){if(n<2)return false;for(unsigned d=2;d*d<=n;++d)if(n%d==0)return false;return true;}
void setup_binary(){
    for(unsigned p:{2U,3U,7U,19U,31U,43U,67U,79U,139U,223U}){
        unsigned q=p==2?8:p==3?9:p;unsigned test=p==2?16:q;BinaryLocal l{int(p),int(q),std::vector<char>(q)};
        if(p>3){std::vector<unsigned> values;for(unsigned x=0;x<test;++x){U s=U(x)*x%test*x%test;values.push_back(s*s%test);}
            for(auto a:values)for(auto b:values)l.units[(a+b)%test]=1;}
        locals.push_back(std::move(l));
    }
}
bool fraction_listing=false, all_intermediates=false, count_only=false;
struct Counts{U shapes=0,intermediate=0,principal=0,small=0,local=0;};
bool binary_ok(const mpz_class &n){
    for(const auto &l:locals){
        unsigned char residue=mpz_fdiv_ui(n.get_mpz_t(),l.q);
        unsigned char v=0;
        if(residue%l.p==0){mpz_class tmp=n,p=l.p;v=mpz_remove(tmp.get_mpz_t(),tmp.get_mpz_t(),p.get_mpz_t())%6;residue=mpz_fdiv_ui(tmp.get_mpz_t(),l.q);}
        if(l.p==2){if(!(v==0?residue==1:v==1 && (residue==1 || residue==5)))return false;}
        else if(l.p==3){if(v || (residue!=1 && residue!=2))return false;}
        else if(v || !l.units[residue])return false;
    }
    return true;
}
struct Search {
    U min_f,max_f,wing;int a,b,c;U sum;std::array<U,3> shape_mod;Counts &ct;
    void visit(U f,U g,bool principal){
        if(f<min_f || f>max_f)return;
        ++ct.intermediate;if(principal)++ct.principal;
        if(fraction_listing){std::cout<<f<<' '<<g<<' '<<principal<<'\n';return;}
        if(std::gcd(f,42UL)!=1)return;
        for(int i=0;i<3;++i){const auto &l=low[i];if(g%l.p && (shape_mod[i]==0 || l.sixth[f%l.m]!=shape_mod[i]*l.sixth[g%l.m]%l.m))return;}
        ++ct.small; mpz_class n=sixth(f)-sum*sixth(g);assert(n>0);
        if(!binary_ok(n))return;
        // At a 3 mod 4 prime, every sixth-power sum has valuation a multiple of six.
        static const auto inert=[](){std::vector<unsigned> ps;for(unsigned p=11;p<1100;p+=4)if(prime(p))ps.push_back(p);return ps;}();
        for(auto p:inert)if(mpz_divisible_ui_p(n.get_mpz_t(),p)){
            mpz_class w,pp=p;auto e=mpz_remove(w.get_mpz_t(),n.get_mpz_t(),pp.get_mpz_t());if(e%6)return;}
        ++ct.local;std::cout<<a<<' '<<b<<' '<<c<<' '<<f<<' '<<g<<' '<<principal<<' '<<n<<'\n';
    }
    void run(){
        ++ct.shapes;
        for(int i=0;i<3;++i){const auto &l=low[i];int cnt=(a%l.p!=0)+(b%l.p!=0)+(c%l.p!=0);shape_mod[i]=cnt==1?sum%l.m:0;}
        mpz_class zz=sum,root;bool exact=mpz_root(root.get_mpz_t(),zz.get_mpz_t(),6);assert(!exact);
        U p0=1,q0=0,p1=root.get_ui(),q1=1;
        bool upper=true;
        while(p0+p1<=max_f){
            U cap=(max_f-p0)/p1,limit=cap+wing+1;
            auto side=[&](U k){U f=p0+k*p1,g=q0+k*q1;mpz_class n=sixth(f)-sum*sixth(g);assert(n!=0);return upper?n>0:n<0;};
            U yes=0,no=1;while(no<=limit && side(no)){yes=no;no=std::min(limit+1,2*no);}
            while(yes+1<no){U m=yes+(no-yes)/2;if(side(m))yes=m;else no=m;}
            assert(yes>0);bool full=yes<limit;
            if(upper){
                auto emit=[&](U k){visit(p0+k*p1,q0+k*q1,full&&k==yes);};
                if(all_intermediates){
                    U start=min_f>p0 ? (min_f-p0+p1-1)/p1 : 1;
                    start=std::max(start,1UL); U finish=std::min(yes,cap);
                    if(start<=finish){
                        if(count_only){ct.intermediate+=finish-start+1;if(full && yes<=finish)++ct.principal;}
                        else for(U k=start;k<=finish;++k)emit(k);
                    }
                }else{
                U left=std::min({yes,cap,wing});for(U k=1;k<=left;++k)emit(k);
                if(full){U right=std::min(yes,cap);U start=std::max(left+1,yes>wing?yes-wing:1UL);
                    for(U k=start;k<=right;++k)emit(k);}
                }
            }
            if(yes>=cap)break;
            U p=p0+yes*p1,q=q0+yes*q1;p0=p1;q0=q1;p1=p;q1=q;upper=!upper;
        }
    }
};
int main(int argc,char **argv){
    if(argc!=5 && argc!=8)return 1;
    fraction_listing=argc==8;
    int h=std::stoi(argv[1]);U lo=std::stoul(argv[2]),hi=std::stoul(argv[3]);
    std::string mode=argv[4]; all_intermediates=mode=="all" || mode=="count-all";count_only=mode=="count-all";
    U w=all_intermediates?0:std::stoul(mode);
    if(h<1 || h>1000 || !lo || hi<lo || hi>1000000000000UL || w>10000)return 1;
    setup();setup_binary();Counts ct;
    std::vector<U> sx(h+1);for(int i=1;i<=h;++i)sx[i]=sixth(i).get_ui();
    for(int c=1;c<=h;++c)for(int b=1;b<=c;++b)for(int a=1;a<=b;++a)if(std::gcd(a,std::gcd(b,c))==1){
        if(fraction_listing && (a!=std::stoi(argv[5]) || b!=std::stoi(argv[6]) || c!=std::stoi(argv[7])))continue;
        Search s{lo,hi,w,a,b,c,sx[a]+sx[b]+sx[c],{},ct};s.run();}
    std::cerr<<"height="<<h<<" F="<<lo<<".."<<hi<<" wing="<<mode<<" shapes="<<ct.shapes<<" upper_fractions="<<ct.intermediate<<" principal="<<ct.principal<<" passed_237="<<ct.small<<" remaining="<<ct.local<<'\n';
}
