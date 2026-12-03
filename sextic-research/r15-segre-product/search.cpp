#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <gmpxx.h>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

using U64=std::uint64_t;
using U128=__uint128_t;
using Factors=std::vector<U64>;

U128 sixth(U64 x) { U128 c=U128(x)*x*x; return c*c; }
mpz_class big(U128 x) {
    mpz_class z;
    mpz_import(z.get_mpz_t(),1,1,sizeof(x),0,0,&x);
    return z;
}
mpz_class mp_sixth(const mpz_class &x) {
    mpz_class y;
    mpz_pow_ui(y.get_mpz_t(),x.get_mpz_t(),6);
    return y;
}
U64 mulmod(U64 a,U64 b,U64 q) { return q<=UINT32_MAX ? a*b%q : U128(a)*b%q; }
U64 powmod(U64 a,U64 n,U64 q) {
    U64 out=1;
    while(n) { if(n&1)out=mulmod(out,a,q); a=mulmod(a,a,q); n>>=1; }
    return out;
}
bool prime(U64 n) {
    if(n<2)return false;
    for(U64 p:{2,3,5,7,11,13,17,19,23,29,31,37})if(n%p==0)return n==p;
    U64 d=n-1; unsigned s=std::countr_zero(d); d>>=s;
    for(U64 a:{2,325,9375,28178,450775,9780504,1795265022}) {
        if(a%n==0)continue;
        U64 y=powmod(a%n,d,n);
        if(y==1 || y==n-1)continue;
        bool pass=false;
        for(unsigned i=1;i<s;++i) { y=mulmod(y,y,n); if(y==n-1){pass=true; break;} }
        if(!pass)return false;
    }
    return true;
}
U64 divisor(U64 n) {
    for(U64 c=1;;++c) {
        auto step=[&](U64 x){ return (mulmod(x,x,n)+c)%n; };
        U64 x=0,y=2,ys=2,g=1;
        for(U64 width=1;g==1 && width<(1U<<19);width*=2) {
            x=y;
            for(U64 i=0;i<width;++i)y=step(y);
            for(U64 j=0;j<width && g==1;j+=64) {
                ys=y; U64 q=1;
                for(U64 i=0;i<std::min<U64>(64,width-j);++i) {
                    y=step(y); q=mulmod(q,x>y?x-y:y-x,n);
                }
                g=std::gcd(q,n);
            }
        }
        if(g==n) {
            do {ys=step(ys); g=std::gcd(x>ys?x-ys:ys-x,n);} while(g==1);
        }
        if(g>1 && g<n)return g;
    }
}
void split(U64 n,Factors &out) {
    if(n==1)return;
    if(prime(n)) {out.push_back(n);return;}
    U64 g=divisor(n);split(g,out);split(n/g,out);
}
void factor(U64 n,Factors &out) {
    static const std::vector<int> small=[] {std::vector<int> a;for(int p=2;p<=251;++p)if(prime(p))a.push_back(p);return a;}();
    for(unsigned p:small) {
        if(U64(p)*p>n)break;
        while(n%p==0){n/=p;out.push_back(p);}
    }
    split(n,out);
}

constexpr unsigned chars=20;
constexpr U64 digit_mask=(1ULL<<chars)-1;
struct Character { unsigned p; std::vector<int> exponent; };
struct Signature {
    std::vector<Character> local;
    Signature() {
        for(unsigned p=7;local.size()<chars;p+=12)if(prime(p)) {
            unsigned w=1;
            while(powmod(w,(p-1)/2,p)==1 || powmod(w,(p-1)/3,p)==1) ++w;
            Character c{p,std::vector<int>(p,-1)};
            // w generates the quotient of order six, but need not generate the full group.
            unsigned z=powmod(w,(p-1)/6,p);
            std::array<unsigned,6> mu{};mu[0]=1;
            for(unsigned j=1;j<6;++j)mu[j]=mu[j-1]*z%p;
            for(unsigned a=1;a<p;++a){unsigned v6=powmod(a,(p-1)/6,p);auto at=std::find(mu.begin(),mu.end(),v6);assert(at!=mu.end());c.exponent[a]=int(at-mu.begin());}
            local.push_back(std::move(c));
        }
    }
    U64 operator()(U128 x) const {
        assert(x); U64 h=0;
        for(unsigned i=0;i<chars;++i) {
            const auto &c=local[i]; U128 u=x; unsigned v=u%c.p;
            while(!v){u/=c.p;v=u%c.p;}
            unsigned e=c.exponent[v];
            if(e%3==1)h|=1ULL<<i;
            if(e%3==2)h|=1ULL<<(chars+i);
            if(e&1)h|=1ULL<<(2*chars+i);
        }
        return h;
    }
};
U64 difference(U64 x,U64 y) {
    U64 a=x&digit_mask,b=(x>>chars)&digit_mask;
    U64 c=(y>>chars)&digit_mask,d=y&digit_mask; // Negate the second ternary digit.
    U64 x0=~(a|b)&digit_mask,y0=~(c|d)&digit_mask;
    U64 lo=(x0&c)|(a&y0)|(b&d),hi=(x0&d)|(b&y0)|(a&c);
    return lo|(hi<<chars)|((x^y)&(digit_mask<<(2*chars)));
}
struct Shape {int u,v;U64 signature;U128 sum;};
struct Hit {int i,j;mpz_class num,den;};
struct Counters {U64 local=0, inert=0, factored=0, everywhere=0, viable=0, candidates=0, characters=0, hits=0;};
struct Catalog {
    Signature sig;
    std::vector<Shape> shapes;
    std::unordered_map<U64,std::vector<int>> by_prime, by_sig;
    Catalog(int h) {
        Factors fs;
        for(int v=1;v<=h;++v)for(int u=1;u<=v;++u)if(std::gcd(u,v)==1) {
            U64 a=U64(u)*u,b=U64(v)*v;
            U128 sum=sixth(u)+sixth(v);
            U64 g4=b*(b-a)+a*a;
            fs.clear();factor(a+b,fs);factor(g4,fs);
            std::sort(fs.begin(),fs.end()); U128 check=1;for(U64 p:fs)check*=p; assert(check==sum);
            U64 key=sig(sum);int index=shapes.size();shapes.push_back({u,v,key,sum});
            by_sig[key].push_back(index);
            for(auto i=fs.begin();i!=fs.end();) {auto j=std::upper_bound(i,fs.end(),*i);if((j-i)%6)by_prime[*i].push_back(index);i=j;}
        }
    }
    std::vector<Hit> lookup(U128 target,Factors fs,Counters &count) const {
        std::sort(fs.begin(),fs.end());U128 check=1;for(U64 p:fs)check*=p;assert(check==target);
        const std::vector<int> *rare=nullptr;
        for(auto i=fs.begin();i!=fs.end();) {
            auto j=std::upper_bound(i,fs.end(),*i);
            if((j-i)%6) {
                auto it=by_prime.find(*i);
                if(it==by_prime.end())return {};
                if(!rare || it->second.size()<rare->size())rare=&it->second;
            }
            i=j;
        }
        ++count.viable;
        std::vector<Hit> hits;U64 key=sig(target);
        auto probe=[&](int i) {
            ++count.candidates;auto it=by_sig.find(difference(key,shapes[i].signature));
            if(it==by_sig.end())return;
            for(int j:it->second) {
                // The rare bucket can contain either of the two factors. Keep both orders until exact recovery.
                ++count.characters;
                mpz_class a=big(target),b=big(shapes[i].sum)*big(shapes[j].sum),g;
                mpz_gcd(g.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());a/=g;b/=g;
                mpz_class n,d;
                if(mpz_root(n.get_mpz_t(),a.get_mpz_t(),6) && mpz_root(d.get_mpz_t(),b.get_mpz_t(),6)) {
                    int lo=std::min(i,j),hi=std::max(i,j);
                    if(std::none_of(hits.begin(),hits.end(),[&](auto &x){return x.i==lo && x.j==hi;}))hits.push_back({lo,hi,n,d});
                }
            }
        };
        if(rare)for(int i:*rare)probe(i);else for(int i=0;i<int(shapes.size());++i)probe(i);
        count.hits+=hits.size();return hits;
    }
};
bool local237(U128 x) {
    for(unsigned p:{2,3,7}) {
        unsigned v=0;U128 n=x;
        while(n%p==0){n/=p;++v;}
        if(p==2) {unsigned u=n%8;v%=6;if(!(v==0?u==1:((v==1 || v==2)&&(u==1 || u==5))))return false;}
        else {unsigned u=n%(p==3?9:7);if(v%6 || (u!=1 && u!=2 && u!=4))return false;}
    }
    return true;
}
bool other_local(U128 target, const Factors &sorted) {
    for(auto i=sorted.begin();i!=sorted.end();) {
        auto j=std::upper_bound(i,sorted.end(),*i);
        if((*i)%4==3 && (j-i)%6)return false;
        i=j;
    }
    for(unsigned p:{19,31}) {
        U128 u=target;while(u%p==0)u/=p;
        unsigned v=u%p;
        if(p==19 && (v==10 || v==13 || v==15))return false;
        if(p==31 && (v==11 || v==13 || v==21 || v==22 || v==26))return false;
    }
    return true;
}
std::vector<int> smallest_factors(int maxn) {
    std::vector<int> spf(maxn+1);
    for(int p=2;p<=maxn/p;++p)if(!spf[p])for(int n=p*p;n<=maxn;n+=p)if(!spf[n])spf[n]=p;
    return spf;
}
void append_small(int n,const std::vector<int> &spf,Factors &fs) {
    while(n>1){int p=spf[n]?spf[n]:n;fs.push_back(p);n/=p;}
}
struct Inert {int p;U128 p6;std::vector<int> r;};
std::vector<Inert> inert_primes() {
    std::vector<Inert> s;
    for(int p=11;p<=211;p+=4)if(prime(p)){Inert v{p,sixth(p),{}};for(int e=0;e<p;++e)v.r.push_back(sixth(e)%p);s.push_back(v);}
    return s;
}
void output_witness(const Catalog &c,const Hit &h,int f,int e) {
    const Shape &a=c.shapes[h.i],&b=c.shapes[h.j];
    std::array<mpz_class,6> v{h.num*a.u*b.u,h.num*a.u*b.v,h.num*a.v*b.u,h.num*a.v*b.v,h.den*e,h.den*f};
    mpz_class g=0;for(const auto &x:v)mpz_gcd(g.get_mpz_t(),g.get_mpz_t(),x.get_mpz_t());
    for(auto &x:v)x/=g;
    mpz_class total=0;for(int i=0;i<5;++i){assert(v[i]>0);total+=mp_sixth(v[i]);}assert(total==mp_sixth(v[5]));
    std::cout<<"FOUND";for(auto &x:v)std::cout<<' '<<x;std::cout<<std::endl;
}
void character_collisions(const Catalog &c) {
    for(const auto &entry:c.by_sig) {
        const auto &bucket=entry.second;
        for(std::size_t i=0;i<bucket.size();++i)for(std::size_t j=i+1;j<bucket.size();++j) {
            const auto &a=c.shapes[bucket[i]], &b=c.shapes[bucket[j]];
            mpz_class x=big(a.sum),y=big(b.sum),g,u,v;
            mpz_gcd(g.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());x/=g;y/=g;
            bool exact=mpz_root(u.get_mpz_t(),x.get_mpz_t(),6) && mpz_root(v.get_mpz_t(),y.get_mpz_t(),6);
            std::cout<<"shape_signature_collision "<<a.u<<' '<<a.v<<' '<<b.u<<' '<<b.v<<" exact_same_class="<<exact<<'\n';
        }
    }
}
void controls(const Catalog &c) {
    U64 a=U64(sixth(2)+sixth(11)),b=U64(sixth(9)+sixth(13));
    U128 target=U128(a)*b/sixth(5)*sixth(7);assert(target*sixth(5)==U128(a)*b*sixth(7));
    assert(difference(c.sig(target),c.sig(a))==c.sig(b));
    assert(local237(target));Factors fs;factor(a,fs);factor(b,fs);
    for(int i=0;i<6;++i){fs.erase(std::find(fs.begin(),fs.end(),5));fs.push_back(7);}
    Counters count;auto hits=c.lookup(target,fs,count);bool matched=false;
    for(auto &h:hits){const auto &x=c.shapes[h.i],&y=c.shapes[h.j];if(x.u==2 && x.v==11 && y.u==9 && y.v==13 && h.num==7 && h.den==5)matched=true;}
    assert(matched);fs.push_back(11);assert(c.lookup(target*11,fs,count).empty());
    // The shape pairing also permits equal ratios and cancellation of two valuations of three.
    Factors same;factor(a,same);factor(a,same);
    for(int i=0;i<6;++i)same.erase(std::find(same.begin(),same.end(),5));
    U128 repeated=U128(a)*a/sixth(5);
    auto diagonal=c.lookup(repeated,same,count);
    assert(std::any_of(diagonal.begin(),diagonal.end(),[&](const Hit &v){return v.i==v.j && c.shapes[v.i].u==2 && c.shapes[v.i].v==11 && v.num==1 && v.den==5;}));
    for(unsigned x=1;x<=30;++x)for(unsigned y=1;y<=30;++y)assert(difference(c.sig(U128(x)*y),c.sig(x))==c.sig(y));
    std::cout<<"control target="<<big(target)<<" shapes=(2,11),(9,13) reduced_scale=7/5 quartet=126/5,182/5,693/5,1001/5 repeated_scale=1/5 negative_control=passed\n";
}
void interval(const Catalog &c,int h,int low,int high,const std::vector<int> &spf) {
    Counters s;auto inert=inert_primes();const int mod7=117649;
    std::vector<int> roots;for(int r=1;r<mod7;++r)if(powmod(r,6,mod7)==1)roots.push_back(r);assert(roots.size()==6);
    for(int f=std::max(low,2);f<=high;++f) {
        if(std::gcd(f,42)>1)continue;
        auto test=[&](int e) {
            if((e&1) && (f-e)%32 && (f+e)%32)return;
            if(e%3 && (f-e)%243 && (f+e)%243)return;
            if(std::gcd(f,e)!=1)return;
            U128 target=sixth(f)-sixth(e);if(!local237(target))return; ++s.local;
            for(const auto &v:inert)if(v.r[f%v.p]==v.r[e%v.p] && target%v.p6!=0)return;
            ++s.inert;
            U64 fe=U64(f)*e,ff=U64(f)*f,ee=U64(e)*e;Factors fs;append_small(f-e,spf,fs);append_small(f+e,spf,fs);factor(ff-fe+ee,fs);factor(ff+fe+ee,fs);
            ++s.factored;
            std::sort(fs.begin(),fs.end());if(!other_local(target,fs))return; ++s.everywhere;
            for(const auto &hit:c.lookup(target,std::move(fs),s))output_witness(c,hit,f,e);
        };
        for(int e=7;e<f;e+=7)test(e);
        for(int r:roots){int e=U64(r)*f%mod7;for(;e<f;e+=mod7)test(e);}
    }
    std::cout<<"shape_height="<<h<<" shapes="<<c.shapes.size()<<" signature_keys="<<c.by_sig.size()<<" support_primes="<<c.by_prime.size()<<" endpoints="<<low<<".."<<high
             <<" local237="<<s.local<<" small_inert="<<s.inert<<" factored="<<s.factored<<" everywhere_local="<<s.everywhere<<" bucket_viable="<<s.viable<<" bucket_entries_probed="<<s.candidates
             <<" character_matches="<<s.characters<<" hits="<<s.hits<<'\n';
}

int main(int argc,char **argv) {
    if(argc<4 || argc%2!=0)return 1;
    int h=std::stoi(argv[1]),max_f=0;
    if(h<13 || h>15000)return 1;
    std::vector<std::pair<int,int>> ranges;
    for(int i=2;i<argc;i+=2){int low=std::stoi(argv[i]),high=std::stoi(argv[i+1]);
        if(low<1 || high<low || high>5000000)return 1;
        ranges.push_back({low,high});max_f=std::max(max_f,high);
    }
    Catalog c(h);controls(c);character_collisions(c);auto spf=smallest_factors(2*max_f);
    for(auto [low,high]:ranges){interval(c,h,low,high,spf);std::cout.flush();}
}
