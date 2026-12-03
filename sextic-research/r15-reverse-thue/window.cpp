#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <unordered_map>
#include <vector>
#include <gmpxx.h>
using namespace std;
using Big=mpz_class;
using W=__uint128_t;
W six(int a){W c=W(a)*a*a;return c*c;}
Big bigsix(uint64_t a){Big c=Big(a)*a*a;return c*c;}
struct Tables {
    int H;
    vector<W> powers;
    const array<int,3> p={2,3,7}, m={64,729,117649};
    array<vector<vector<int>>,3> unit;
    vector<int> all;
    vector<pair<int,vector<bool>>> local;
    unordered_map<uint64_t,int> values;
    explicit Tables(int h):H(h),powers(H+1){
        for(int j=0;j<3;++j)unit[j].resize(m[j]);
        for(int x=1;x<=H;++x){
            powers[x]=six(x);all.push_back(x);
            for(int j=0;j<3;++j)if(x%p[j])unit[j][powers[x]%m[j]].push_back(x);
            // Repeated low limbs are handled by the additional integer sixth-root fallback.
            uint64_t lo=powers[x];auto [i,added]=values.emplace(lo,x);if(!added)i->second=0;
        }
        for(int mod:{13,19,31,37,43,61,67,73,109,127,169,343}){
            vector<bool> fixed(mod),pairs(mod),triple(mod);
            for(int x=0;x<mod;++x)fixed[six(x)%mod]=true;
            for(int x=0;x<mod;++x)for(int y=0;y<mod;++y)if(fixed[x]&&fixed[y])pairs[(x+y)%mod]=true;
            for(int x=0;x<mod;++x)for(int y=0;y<mod;++y)if(pairs[x]&&fixed[y])triple[(x+y)%mod]=true;
            if(count(triple.begin(),triple.end(),false))local.emplace_back(mod,move(triple));
        }
    }
    bool search(W N,int F,int A,array<int,3>&ans,bool& pass)const{
        pass=false;
        for(auto&[mod,good]:local)if(!good[N%mod])return false;
        pass=true;
        array<uint64_t,3> residue;
        for(int j=0;j<3;++j)residue[j]=six(F%m[j])%m[j];
        array<vector<int>,8> set;
        for(int mask=0;mask<8;++mask){
            auto* base=&all;
            for(int j=0;j<3;++j)if(mask&(1<<j)){
                const auto& s=unit[j][residue[j]];if(s.size()<base->size())base=&s;
            }
            for(int x:*base){
                if(powers[x]>=N)break;
                bool ok=true;
                for(int j=0;j<3;++j){
                    if(mask&(1<<j)){if(x%p[j]==0||powers[x]%m[j]!=residue[j]){ok=false;break;}}
                    else if(x%p[j]){ok=false;break;}
                }
                if(ok)set[mask].push_back(x);
            }
        }
        // Position 0 is the unique 7-unit; try every position for 3 and for 2.
        for(int j=0;j<3;++j)for(int i=(A%2?-1:0);i<(A%2?0:3);++i){
            array<int,3> mask={4,0,0};mask[j]|=2;if(i>=0)mask[i]|=1;
            sort(mask.begin(),mask.end(),[&](int a,int b){return set[a].size()<set[b].size();});
            if(set[mask[0]].empty())continue;
            for(int x:set[mask[0]])for(int y:set[mask[1]]){
                W s=powers[x]+powers[y];if(s>=N)break;W rem=N-s;
                auto it=values.find(uint64_t(rem));if(it==values.end())continue;
                int z=it->second;
                if(!z){
                    auto jt=lower_bound(powers.begin()+1,powers.end(),rem);
                    if(jt==powers.end()||*jt!=rem)continue;
                    z=int(jt-powers.begin());
                }
                if(powers[z]!=rem)continue;
                if(!binary_search(set[mask[2]].begin(),set[mask[2]].end(),z))continue;
                ans={x,y,z};return true;
            }
        }
        return false;
    }
};
int main(int argc,char**argv){
    assert(argc==6);
    int q=stoi(argv[1]),H=stoi(argv[2]),prefix=stoi(argv[3]),A0=stoi(argv[4]);
    ifstream extras(argv[5]);assert(extras.good()); Tables T(H);
    Big L=Big(3)*bigsix(H);uint64_t candidates=0,local=0,hits=0;
    auto process=[&](int F,int A,const Big& n){
        assert(gcd(F,42)==1 && A%(q==2?42:21)==0 && n>0 && n<=L && n==bigsix(F)-q*bigsix(A));
        ++candidates; array<int,3> ans;bool pass;
        W wn=0;size_t words=0;assert(mpz_sizeinbase(n.get_mpz_t(),2)<=128);mpz_export(&wn,&words,-1,sizeof(W),0,0,n.get_mpz_t());if(T.search(wn,F,A,ans,pass)){
            cout<<"HIT "<<F<<" "<<A<<" "<<ans[0]<<" "<<ans[1]<<" "<<ans[2]<<"\n";++hits;
        }
        local+=pass;
    };
    long double beta=powl((long double)q,1.0L/6);
    int step=q==2?42:21;
    uint64_t before=0,after=0,eligible=0;
    for(int A=step;A<=A0;A+=step){
        Big base=q*bigsix(A);int f=floorl(beta*A)+1;
        while(bigsix(f)<=base)++f;
        while(f>1&&bigsix(f-1)>base)--f;
        for(int F=max(prefix+1,f);;F++){
            Big N=bigsix(F)-base;if(N>L)break;++before;
            if(gcd(F,42)==1)process(F,A,N);
        }
    }
    uint64_t f,a,gmax;
    while(extras>>f>>a>>gmax)for(uint64_t g=1;g<=gmax;++g){
        if(a*g<=uint64_t(A0)||f*g<=uint64_t(prefix))continue;
        ++after;
        if(gcd(f*g,uint64_t(42))!=1||a*g%step)continue;
        ++eligible;process(f*g,a*g,bigsix(f*g)-q*bigsix(a*g));
    }
    cout<<q<<" H "<<H<<" prefix "<<prefix<<" A0 "<<A0<<" narrow "<<before<<" extra "<<after
        <<" eligible_extra "<<eligible<<" primitive_local "<<candidates<<" triple_mod "<<local<<" hits "<<hits<<"\n";
    // Independent planted positive triple obeying F's three singleton classes.
    array<int,3> ans;bool pass; int F=43;
    int u=43,v=42,w=84;
    if(H>=84){assert(T.search(six(u)+six(v)+six(w),F,42,ans,pass));assert(six(ans[0])+six(ans[1])+six(ans[2])==six(u)+six(v)+six(w));}
}
