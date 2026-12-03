// Scan reduced four-term shapes by increasing height with independent residue tables.
// Build with c++ -O3 -std=c++17 scan_shapes.cpp -o scan. Run: scan TABLE FROM TO.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <vector>

using U = std::uint64_t;
using Row = std::array<U,4>;
struct Test {
    int m, count;
    std::vector<int> id;
    std::vector<char> ok;
    int key(int a,int b,int c,int d) const {
        return ((a*count+b)*count+c)*count+d;
    }
    bool accepts(const Row& r) const {
        return ok[key(id[r[0]%m],id[r[1]%m],id[r[2]%m],id[r[3]%m])];
    }
};
int main(int argc,char**argv){
    assert(argc==4 || argc==5);
    int lo=std::stoi(argv[2]), hi=std::stoi(argv[3]);
    assert(lo>=1 && lo<=hi && hi<=50);
    std::ifstream in(argv[1]);int nt;in>>nt;
    std::array<std::array<std::vector<Row>,6>,2> special;
    for(auto&pr:special)for(auto&v:pr){int n;in>>n;v.resize(n);for(auto&r:v)for(auto&x:r)in>>x;}
    std::vector<Test> tests(nt);
    for(Test&t:tests){
        int n;in>>t.m>>t.count>>n;t.id.resize(t.m);for(int&v:t.id)in>>v;
        t.ok.resize(t.count*t.count*t.count*t.count);
        while(n--){int a,b,c,d;in>>a>>b>>c>>d;t.ok[t.key(a,b,c,d)]=1;}
    }
    assert(in);
    std::vector<U> sixth(hi+1);
    for(U i=1;i<=static_cast<U>(hi);++i)sixth[i]=i*i*i*i*i*i;
    int limit=std::sqrt(4*sixth[hi])+1;
    std::vector<char> comp(limit+1);
    std::vector<int> primes;
    for(int p=2;p<=limit;++p)if(!comp[p]){
        primes.push_back(p);
        if(p<=limit/p)for(int q=p*p;q<=limit;q+=p)comp[q]=1;
    }
    auto candidates=[&](U k){
            U n=k;
            int ex[2]={0,0};
            for(int j=0;j<2;++j){int p=j+2;while(n%p==0){++ex[j];n/=p;}}
            std::vector<Row> rows;
            for(auto&r:special[0][ex[0]%6])for(auto&s:special[1][ex[1]%6]){
                rows.push_back({r[0]*s[0],r[1]*s[1],r[2]*s[2],r[3]*s[3]});
            }
            auto distribute=[&](U p,int e){
                if(e%6==0)return;
                U power=1;for(int j=0;j<e%6;++j)power*=p;
                std::vector<Row> nxt;
                for(auto r:rows)for(int j=0;j<(p%3==1?4:2);++j){
                    auto s=r;s[j]*=power;nxt.push_back(s);
                }
                rows.swap(nxt);
            };
            for(int p:primes){
                if(U(p)*p>n)break;
                if(n%p)continue;
                int e=0;do{n/=p;++e;}while(n%p==0);distribute(p,e);
            }
            if(n>1)distribute(n,1);
            return rows;
    };
    if(argc==5){
        std::ifstream inputs(argv[4]); U k;
        while(inputs>>k){
            assert(k<=4*sixth[hi]);
            auto rows=candidates(k);
            std::vector<Row> good;
            for(auto r:rows){
                if(std::all_of(tests.begin(),tests.end(),[&](const auto& t){return t.accepts(r);}))good.push_back(r);
            }
            std::cout<<k<<" "<<rows.size()<<" "<<good.size();
            std::sort(good.begin(),good.end());
            for(const Row& r:good)for(U w:r)std::cout<<" "<<w;
            std::cout<<"\n";
        }
        return 0;
    }
    U shapes=0,survivors=0;
    for(int d=lo;d<=hi;++d) {
        U unresolved=0;
        for(int a=1;a<=d;++a)for(int b=a;b<=d;++b)for(int c=b;c<=d;++c) {
            if(std::gcd(std::gcd(a,b),std::gcd(c,d))!=1)continue;
            ++shapes;U k=sixth[a]+sixth[b]+sixth[c]+sixth[d];
            auto rows=candidates(k);
            bool first=true;
            for(auto&r:rows){
                // s divides 27*k because only p=3 can introduce an extra
                // sixth power in the two quadratic coefficients.
                U s=3*r[2]*r[3];U v=std::sqrt(static_cast<long double>(s));
                if(v*v==s || (v+1)*(v+1)==s)continue;
                bool good=true;
                for(auto&t:tests)if(!t.accepts(r)){good=false;break;}
                if(good){
                    ++survivors;if(first){++unresolved;first=false;}
                    std::cout<<"survivor "<<a<<" "<<b<<" "<<c<<" "<<d<<" K "<<k<<" coeff";
                    for(U w:r)std::cout<<" "<<w;
                    std::cout<<std::endl;
                }
            }
        }
        std::cout<<"height "<<d<<" cumulative_shapes "<<shapes<<" unresolved_shapes_at_height "<<unresolved<<" cumulative_assignments "<<survivors<<std::endl;
    }
}
