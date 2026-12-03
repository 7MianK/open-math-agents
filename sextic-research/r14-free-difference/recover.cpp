#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
using W=__uint128_t;
struct Hash {
    size_t operator()(W n) const {
        uint64_t x=uint64_t(n) ^ (uint64_t(n>>64)*0x9e3779b97f4a7c15ULL);
        x ^= x>>30; x*=0xbf58476d1ce4e5b9ULL; x^=x>>27;
        return x;
    }
};
W number(const string& x) { W n=0; for(char c:x) n=10*n+unsigned(c-'0'); return n; }
W six(int a){W x=W(a)*a*a;return x*x;}
using Shape=array<int,4>;
const array<int,3> ps={2,3,7}, ks={8,9,7}, mods={64,729,117649};
int main(int argc,char**argv){
    if(argc<3) return 1;
    int H=stoi(argv[1]);
    vector<W> powers(H+1); for(int a=1;a<=H;++a)powers[a]=six(a);
    vector<vector<Shape>> shapes(125);
    auto tag=[](array<int,3> k){return k[0]+5*k[1]+25*k[2];};
    for(int a=0;a<8;++a)for(int b=a;b<8;++b)for(int c=b;c<8;++c)for(int d=c;d<8;++d){
        Shape ids={a,b,c,d};array<int,3> k{};
        for(int m:ids) for(int i=0;i<3;++i)k[i]+=(m>>i)&1;
        shapes[tag(k)].push_back(ids);
    }
    uint64_t rows=0, possible=0, shapes_tested=0, insertions=0, probes=0, hits=0;
    for(int f=2;f<argc;++f){
        ifstream src(argv[f]); assert(src.good());
        string sn,su,sv,sd;
        while(src>>sn>>su>>sv>>sd){
            ++rows; W n=number(sn); array<int,3> k{};
            bool valid=true;for(int i=0;i<3;++i){k[i]=n%ks[i];if(k[i]>4)valid=false;}
            if(!valid)continue;
            array<vector<int>,8> sets;
            for(int a=1;a<=H;++a){
                W p=powers[a];if(p>=n)break; if(p+3*powers[H]<n)continue;
                int mask=0;bool ok=true;
                for(int i=0;i<3;++i)if(a%ps[i]){
                    mask|=1<<i;
                    if(k[i]==1 && p%mods[i]!=n%mods[i]){ok=false;break;}
                }
                if(ok) sets[mask].push_back(a);
            }
            bool nonempty=false, wins=false;
            for(auto masks:shapes[tag(k)]){
                if(any_of(masks.begin(),masks.end(),[&](int i){return sets[i].empty();}))continue;
                nonempty=true; ++shapes_tested;
                // A complementary pair divisible by p contributes 0 modulo p^6.
                // Index compatible pairs before either constructing or probing the hash.
                auto modulus=[&](int a,int b){
                    uint64_t m=1;
                    for(int i=0;i<3;++i)if(!(((a|b)>>i)&1))m*=mods[i];
                    return m;
                };
                using Buckets=unordered_map<uint64_t,vector<int>>;
                map<pair<int,uint64_t>,Buckets> cache;
                auto buckets=[&](int mask,uint64_t mod)->Buckets&{
                    auto [it,added]=cache.try_emplace({mask,mod});
                    if(added) for(int a:sets[mask])it->second[powers[a]%mod].push_back(a);
                    return it->second;
                };
                auto count=[&](int a,int b,uint64_t mod){
                    uint64_t size=0, residue=n%mod;
                    if(mod==1)return (uint64_t)sets[a].size()*sets[b].size();
                    auto& B=buckets(b,mod);
                    for(auto& [r,vals]:buckets(a,mod)){
                        auto it=B.find((residue+mod-r)%mod);
                        if(it!=B.end())size+=(uint64_t)vals.size()*it->second.size();
                    }
                    return size;
                };
                uint64_t best=UINT64_MAX;array<int,4> ord{};
                for(int j=1;j<=3;++j){
                    array<int,4> o={masks[0],masks[j],masks[1+(j%3)],masks[1+((j+1)%3)]};
                    uint64_t first=count(o[0],o[1],modulus(o[2],o[3]));
                    uint64_t last=count(o[2],o[3],modulus(o[0],o[1]));
                    if(!first||!last){best=0;break;}
                    if(first+last>=best)continue;
                    best=first+last;
                    if(first>last){swap(o[0],o[2]);swap(o[1],o[3]);}ord=o;
                }
                if(!best)continue;
                auto visit=[&](int aMask,int bMask,int cMask,int dMask,auto callback){
                    uint64_t mod=modulus(cMask,dMask),residue=n%mod;
                    W minOther=powers[sets[cMask].front()]+powers[sets[dMask].front()];
                    W maxOther=powers[sets[cMask].back()]+powers[sets[dMask].back()];
                    auto& B=buckets(bMask,mod);
                    for(auto& [r,values]:buckets(aMask,mod)){
                        auto it=B.find((residue+mod-r)%mod);
                        if(it==B.end())continue;
                        for(int a:values)for(int b:it->second){
                            if(aMask==bMask && b<a)continue;
                            W s=powers[a]+powers[b];if(s+minOther>n)break;
                            if(s+maxOther<n)continue;
                            if(callback(a,b,s))return;
                        }
                    }
                };
                unordered_map<W,pair<int,int>,Hash> sums;
                visit(ord[0],ord[1],ord[2],ord[3],[&](int a,int b,W p){
                    sums.emplace(p,make_pair(a,b));++insertions;return false;
                });
                if(sums.empty())continue;
                visit(ord[2],ord[3],ord[0],ord[1],[&](int c,int d,W p){
                    ++probes;auto it=sums.find(n-p);
                    if(it==sums.end())return false;
                    auto [a,b]=it->second; assert(powers[a]+powers[b]+p==n);
                    cout<<"HIT "<<sn<<" "<<su<<" "<<sv<<" "<<sd<<" "<<a<<" "<<b<<" "<<c<<" "<<d<<"\n";
                    ++hits;wins=true;return true;
                });
                if(wins)break;
            }
            if(nonempty)++possible;
        }
    }
    cout<<"rows "<<rows<<" shape_possible "<<possible<<" shapes "<<shapes_tested<<" inserted "<<insertions<<" probed "<<probes<<" hits "<<hits<<"\n";
}
