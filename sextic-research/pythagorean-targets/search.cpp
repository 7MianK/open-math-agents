// For each H, test all sorted positive C,D,E with C^6+D^6+E^6=3H^2 and each base coprime to 42.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
using u64=std::uint64_t;
using big=__uint128_t;
struct Sieve{
    int q;
    std::vector<int> sixth;
    std::vector<bool> pairs;
    Sieve(int mod):q(mod),sixth(q),pairs(q){
        std::vector<bool> written(q);
        std::vector<int> vals;
        for(int x=0;x<q;++x){
            u64 v=x*x%q; sixth[x]=(v*v%q)*v%q;
            if(std::gcd(x,std::gcd(q,42))!=1||written[sixth[x]]) continue;
            written[sixth[x]]=true; vals.push_back(sixth[x]);
        }
        for(int a:vals) for(int b:vals) pairs[(a+b)%q]=true;
    }
};
struct Scan{
    std::vector<int> vals;
    std::vector<big> powers;
    std::vector<Sieve> mods;
    u64 candidates=0, exact=0, found=0;
    Scan(int bound){
        for(int x=1;x<=bound;++x) if(std::gcd(x,42)==1){
            big y=big(x)*x*x; vals.push_back(x);powers.push_back(y*y);
        }
        for(int q:{7,9,13,19,31,37,43,61,67,73,79,97,103,109,127,139,151,157,163,181,193,199,211,223,229,241,271,277,307,313,331,337,349,367,373,379,397,64,81,49,125,169,243,343,361,448,729}){
            mods.emplace_back(q);
        }
    }
    void find(u64 H){
        const big square=big(H)*H,total=3*square;
        if(powers.back()<total) throw std::runtime_error("insufficient base bound");
        struct Mask{int q,count;std::vector<bool> ok;};
        std::vector<Mask> masks;
        for(auto& test:mods){
            int q=test.q,target=total%q;Mask m{q,0,std::vector<bool>(q)};
            for(int x=0;x<q;++x)if(test.pairs[(target+q-test.sixth[x])%q]){m.ok[x]=true;++m.count;}
            if(m.count<q)masks.push_back(std::move(m));
        }
        std::sort(masks.begin(),masks.end(),[](const Mask&a,const Mask&b){return a.count*b.q<b.count*a.q;});
        for(int i=std::lower_bound(powers.begin(),powers.end(),square)-powers.begin();powers[i]<total;++i){
            int e=vals[i];++candidates;
            bool pass=true;
            for(const auto& m:masks)if(!m.ok[e%m.q]){pass=false;break;}
            if(!pass)continue;
            ++exact;
            const big R=total-powers[i];
            int top=std::upper_bound(powers.begin(),powers.begin()+i+1,R-1)-powers.begin()-1;
            if(top<0)continue;
            int lo=std::lower_bound(powers.begin(),powers.begin()+top+1,R-powers[top])-powers.begin();
            while(lo<=top){
                big t=powers[lo]+powers[top];
                if(t<R)++lo;
                else if(t>R)--top;
                else{
                    ++found;
                    std::cout<<"point "<<H<<" "<<vals[lo]<<" "<<vals[top]<<" "<<e<<"\n"<<std::flush;
                    ++lo;--top;
                }
            }
        }
    }
};
int main(int argc,char**argv){
    if(argc!=2)return 2;
    Scan program(425000);
    program.find(45991);
    if(!program.found)throw std::runtime_error("positive control failed");
    program.found=program.candidates=program.exact=0;
    std::ifstream f(argv[1]);if(!f)throw std::runtime_error("missing cases");
    u64 h,k,m,n,r,t;int cases=0;
    while(f>>h>>k>>m>>n>>r>>t){
        if(big(k)*t*t*t!=h || big(k)*r*r*r!=big(2)*m*n*(big(m)*m*m*m-big(n)*n*n*n))throw std::runtime_error("triangle product mismatch");
        program.find(h);++cases;
    }
    std::cout<<"targets "<<cases<<" possible largest bases "<<program.candidates<<" exact pair searches "<<program.exact<<" points "<<program.found<<"\n";
}
