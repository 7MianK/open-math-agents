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
    assert(lo>=1 && lo<=hi && hi<=100);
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
    std::vector<U> support;
    auto candidates=[&](U k){
            support.clear();
            U n=k;
            int ex[2]={0,0};
            for(int j=0;j<2;++j){int p=j+2;while(n%p==0){++ex[j];n/=p;}}
            if(ex[1]%3)support.push_back(3);
            std::vector<Row> rows;
            for(auto&r:special[0][ex[0]%6])for(auto&s:special[1][ex[1]%6]){
                rows.push_back({r[0]*s[0],r[1]*s[1],r[2]*s[2],r[3]*s[3]});
            }
            auto distribute=[&](U p,int e){
                if(e%3)support.push_back(p);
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
    // Each class tracks the following increasingly strong necessary conditions:
    // 0: both cubic columns have odd support; 1: both have support outside 2,73;
    // 2: both have support outside 2,73,4861.
    struct Counts {U raw_rejected=0, shapes=0, rows=0, finite_shapes=0, finite_rows=0, full_shapes=0, full_rows=0;};
    auto note=[](bool hit[3],int idx,bool value){hit[idx]|=value;};
    for(int d=lo;d<=hi;++d) {
        U N=0, rowCount=0, finiteRows=0, finiteShapes=0, oldRows=0, oldShapes=0;
        std::array<Counts,3> cols{};
        for(int a=1;a<=d;++a)for(int b=a;b<=d;++b)for(int c=b;c<=d;++c) {
            if(std::gcd(std::gcd(a,b),std::gcd(c,d))!=1)continue;
            ++N; U k=sixth[a]+sixth[b]+sixth[c]+sixth[d];
            auto rows=candidates(k);
            std::array<int,3> ps{0,0,0};
            for(U p:support){++ps[0];if(p!=73)++ps[1];if(p!=73 && p!=4861)++ps[2];}
            for(int j=0;j<3;++j)cols[j].raw_rejected+=(ps[j]<2);
            if(a==6 && b==10 && c==16 && d==51)assert(k==U(73)*241289201 && ps[0]==2 && ps[1]==1);
            bool finite=false, original=false;
            bool supportHit[3]{}, localHit[3]{}, fullHit[3]{};
            for(auto&r:rows) {
                ++rowCount;
                bool seenMinus[3]{}, seenPlus[3]{};
                for(U p:support) {
                    bool minus=(r[0]%p==0 || r[2]%p==0);
                    bool plus=(r[1]%p==0 || r[3]%p==0);
                    assert(minus!=plus);
                    for(int j=0;j<3;++j) {
                        if((j>=1 && p==73) || (j==2 && p==4861))continue;
                        note(seenMinus,j,minus);note(seenPlus,j,plus);
                    }
                }
                bool good=true;
                for(auto&t:tests)if(!t.accepts(r)){good=false;break;}
                // All tables use positive factors; r[2]*r[3] <= 9*k
                // (or use the looser conservative 2^6*3^6*k for product of all rows).
                U s=3*r[2]*r[3], v=std::sqrt(static_cast<long double>(s));
                bool square=(v*v==s || (v+1)*(v+1)==s);
                finite|=good; finiteRows+=good;
                bool old=good && !square;
                original|=old;oldRows+=old;
                for(int j=0;j<3;++j) {
                    bool acc=seenMinus[j] && seenPlus[j];
                    cols[j].rows+=acc;cols[j].finite_rows+=acc && good;cols[j].full_rows+=acc && old;
                    note(supportHit,j,acc);note(localHit,j,acc && good);note(fullHit,j,acc && old);
                }
                if(old) {
                    std::cout<<"survivor "<<a<<" "<<b<<" "<<c<<" "<<d<<" "<<k;
                    for(auto w:r)std::cout<<" "<<w;
                    std::cout<<" cube2 "<<int(seenMinus[0] && seenPlus[0])<<" cube73 "<<int(seenMinus[1] && seenPlus[1])<<" cube4861 "<<int(seenMinus[2] && seenPlus[2])<<std::endl;
                }
            }
            finiteShapes+=finite;oldShapes+=original;
            for(int j=0;j<3;++j){cols[j].shapes+=supportHit[j];cols[j].finite_shapes+=localHit[j];cols[j].full_shapes+=fullHit[j];}
        }
        std::cout<<"height "<<d<<" shapes "<<N<<" rows "<<rowCount<<" residue_shapes "<<finiteShapes<<" residue_rows "<<finiteRows<<" original_shapes "<<oldShapes<<" original_rows "<<oldRows<<std::endl;
        for(int j=0;j<3;++j) {
            auto t=cols[j];
            std::cout<<"filter "<<d<<" "<<j<<" raw_rejected "<<t.raw_rejected<<" shapes "<<t.shapes<<" rows "<<t.rows<<" residue_shapes "<<t.finite_shapes<<" residue_rows "<<t.finite_rows<<" full_shapes "<<t.full_shapes<<" full_rows "<<t.full_rows<<std::endl;
        }
    }
}
