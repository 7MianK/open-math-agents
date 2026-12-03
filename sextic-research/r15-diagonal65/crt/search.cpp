#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <gmpxx.h>
#include <iostream>
#include <numeric>
#include <vector>

using S=long long;
using I=__int128_t;
struct Point {S x,y;};
struct Screen {int q;std::vector<unsigned char> ok;double density;};
I floor_div(I x,I d){assert(d>0);I k=x/d;return k-(x%d<0);}
I ceil_div(I x,I d){return -floor_div(-x,d);}
S narrow(I x){assert(x>-(I(1)<<62) && x<(I(1)<<62));return S(x);}
void clip(I c,I offset,I high,I &lower,I &upper) {
    if(c>0){lower=std::max(lower,ceil_div(1-offset,c));upper=std::min(upper,floor_div(high-offset,c));}
    else if(c<0){lower=std::max(lower,ceil_div(offset-high,-c));upper=std::min(upper,floor_div(offset-1,-c));}
    else if(offset<1 || offset>high){lower=1;upper=0;}
}
mpz_class sixth(mpz_class a){mpz_class out;mpz_pow_ui(out.get_mpz_t(),a.get_mpz_t(),6);return out;}
std::vector<Screen> screens(const mpz_class &n) {
    std::vector<Screen> ss;
    for(int q:{64,9,7,19,31,37,43,61,67,73,79,97,103,109,127,139,151,157,163,181,193,199,211,223,229,241,729}) {
        int r=mpz_fdiv_ui(n.get_mpz_t(),q);std::vector<int> x6(q),goal(q);
        for(int x=0;x<q;++x){int cube=int((1LL*x*x%q)*x%q);x6[x]=cube*cube%q;goal[r*x6[x]%q]=1;}
        Screen s{q,std::vector<unsigned char>(q*q),0};int count=0;
        for(int a=0;a<q;++a)for(int b=0;b<q;++b){s.ok[a*q+b]=goal[(x6[a]+65*x6[b])%q];count+=s.ok[a*q+b];}
        s.density=double(count)/(q*q);if(count<q*q)ss.push_back(std::move(s));
    }
    std::sort(ss.begin(),ss.end(),[](const auto&a,const auto&b){return a.density<b.density;});return ss;
}
struct Counts{std::uint64_t lattice=0,filtered=0,exact=0,hits=0;};
void examine(S u,S v,const mpz_class &n,S bound,S f,S a,S h,const std::vector<Screen> &ss, Counts &counts,bool &planted) {
    ++counts.lattice;
    for(const auto &s:ss)if(!s.ok[(u%s.q)*s.q+v%s.q])return;
    ++counts.filtered;if(std::gcd(u,v)!=1)return;
    ++counts.exact;mpz_class U=(long)u,V=(long)v;
    mpz_class sum=sixth(U)+65*sixth(V);assert(mpz_divisible_p(sum.get_mpz_t(),n.get_mpz_t()));sum/=n;
    mpz_class t;if(!mpz_root(t.get_mpz_t(),sum.get_mpz_t(),6) || t>(long)bound)return;
    ++counts.hits;assert(t>0 && sixth(t)*n==sixth(U)+65*sixth(V));
    std::cout<<"POINT f="<<f<<" a="<<a<<" u="<<u<<" v="<<v<<" t="<<t<<'\n';
    if(f<=0){if(f<0 && u==-f && v==-a && t==11)planted=true;return;}
    mpz_class z=(long)h;
    std::array<mpz_class,6> xs={t*(long)a,t*(long)(2*a),z*U,z*V,2*z*V,t*(long)f};mpz_class g=0;
    for(const auto &x:xs)mpz_gcd(g.get_mpz_t(),g.get_mpz_t(),x.get_mpz_t());
    for(auto &x:xs)x/=g;
    mpz_class check=0;for(int i=0;i<5;++i){assert(xs[i]>0);check+=sixth(xs[i]);}assert(check==sixth(xs[5]));
    std::cout<<"FOUND";for(const auto &x:xs)std::cout<<' '<<x;std::cout<<std::endl;
}
int main(int argc,char **argv){
    if(argc!=2)return 2;
    std::ifstream in(argv[1]);int targets;if(!(in>>targets))return 2;
    while(targets--){
        S f,a,h,T,U,V,step;int rows;mpz_class N;in>>f>>a>>N>>h>>T>>U>>V>>step>>rows;if(!in)return 2;
        const auto ss=screens(N);Counts counts;bool planted=false;
        for(int k=0;k<rows;++k){mpz_class r;Point x,y;in>>r>>x.x>>x.y>>y.x>>y.y;if(!in)return 2;
            I det=I(x.x)*y.y-I(x.y)*y.x;assert(det>0);
            std::array<I,4> extrem{};unsigned n=0;
            for(S X:{S(1),U})for(S Y:{S(1),2*V})extrem[n++]=I(x.x)*Y-I(x.y)*X;
            auto [low,high]=std::minmax_element(extrem.begin(),extrem.end());
            S start=narrow(ceil_div(*low,det)),end=narrow(floor_div(*high,det));
            for(S j=start;j<=end;++j){
                I X=I(j)*y.x,Y=I(j)*y.y,lo=-(I(1)<<115),hi=I(1)<<115;
                clip(x.x,X,U,lo,hi);clip(x.y,Y,2*V,lo,hi);if(lo>hi)continue;
                S begin=narrow(lo),stop=narrow(hi);S u=narrow(X+lo*x.x),ycoord=narrow(Y+lo*x.y);
                for(S i=begin;;++i){assert(u>=1 && u<=U && ycoord>=1 && ycoord<=2*V && ycoord%(2*step)==0);
                    examine(u,ycoord/2,N,T,f,a,h,ss,counts,planted);
                    if(i==stop)break;
                    u+=x.x;ycoord+=x.y;
                }
            }
        }
        if(f<0)assert(planted);
        std::cout<<"ROW f="<<f<<" a="<<a<<" T="<<T<<" lattices="<<rows<<" sites="<<counts.lattice<<" modular="<<counts.filtered<<" exact="<<counts.exact<<" hits="<<counts.hits<<std::endl;
    }
}
