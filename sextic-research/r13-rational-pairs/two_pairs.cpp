#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
using u64=std::uint64_t;
using wide=__uint128_t;
wide sixth(u64 v){wide s=wide(v)*v*v;return s*s;}
std::string decimal(wide n){
  std::string out;
  do{out.push_back(char('0'+n%10));n/=10;}while(n);
  std::reverse(out.begin(),out.end());return out;
}
struct Roots{u64 modulus=1;std::vector<u64> residues{0};};
u64 inverse(u64 a,u64 m){
  std::int64_t t=0,next=1,r=m,s=a%m;
  while(s){auto q=r/s,nt=t-q*next,nr=r-q*s;t=next;next=nt;r=s;s=nr;}
  assert(r==1);return (t+std::int64_t(m))%m;
}
Roots build(int mask){
  Roots ret;
  for(int i=0;i<3;i++){
    int p=std::array<int,3>{2,3,7}[i];bool exc=mask&(1<<i);
    u64 m=exc?u64(sixth(p)):p;
    std::vector<u64> local;
    if(exc){for(u64 a=1;a<m;a++)if(sixth(a)%m==1)local.push_back(a);}
    else local.push_back(0);
    u64 inv=inverse(ret.modulus,m);
    std::vector<u64> joined;
    for(auto a:ret.residues)for(auto b:local){
      joined.push_back(a+ret.modulus*((b+m-a%m)*inv%m));
    }
    ret.modulus*=m;ret.residues=std::move(joined);
  }
  return ret;
}
std::vector<unsigned> bases(unsigned f,const Roots& roots){
  std::vector<unsigned> r;
  for(auto a:roots.residues){
    u64 b=(a*f)%roots.modulus;
    for(u64 j=b?b:roots.modulus;j<f;j+=roots.modulus)r.push_back(j);
  }
  return r;
}
#include <fstream>
#include <unordered_map>
#include <limits>
constexpr unsigned keybits=23;
constexpr u64 keymask=(u64(1)<<keybits)-1;
wide readnum(const std::string&s){wide n=0;for(char c:s){assert(c>='0'&&c<='9');n=10*n+c-'0';}return n;}
struct Record{wide n;unsigned u,v,d;};
struct Item{unsigned base;u64 low;};
#include <tuple>
#include <map>
#include <map>
using I=unsigned;
struct PairValue{wide S;I row;};
struct PairTable{
    I Q,P;u64 modulus;wide scale;
    std::unordered_map<u64,std::vector<PairValue>> buckets;
    std::unordered_multimap<u64,PairValue> index;
};
struct Case{I a,left,right,Fmax;u64 by_gap=0,by_pair=0,hits=0;};
u64 hashwide(wide a){u64 x=u64(a)^(u64(a>>64)*0x9e3779b97f4a7c15ULL);x^=x>>32;return x*0xbf58476d1ce4e5b9ULL;}
wide pow5(I n){wide z=wide(n)*n;return z*z*n;}
I max_base(wide S){
    I lo=1,hi=2;while(sixth(hi)-sixth(hi-1)<=S)hi*=2;
    while(lo+1<hi){I m=(lo+hi)/2;if(sixth(m)-sixth(m-1)<=S)lo=m;else hi=m;}
    return lo;
}
int main(int argc,char**argv){
    if(argc!=4)return 2;const bool count=std::string(argv[2])=="count",control=std::string(argv[2])=="control";
    std::ifstream dict(argv[1]);assert(dict);I u,v,d;std::string ns;
    std::vector<Record> rows;
    while(dict>>ns>>u>>v>>d){auto n=readnum(ns);assert(sixth(u)+sixth(v)==n*sixth(d));rows.push_back({n,u,v,d});}
    assert(rows.size()==22302);
    std::array<Roots,8>wheel;
    std::array<PairTable,8>tabs;
    for(I m=0;m<8;m++){
        wheel[m]=build(m);I q=(m&1?2:1)*(m&2?3:1)*(m&4?7:1);auto&t=tabs[m];
        t.Q=q;t.P=42/q;t.modulus=u64(sixth(t.Q));t.scale=sixth(t.P);
        for(I j=0;j<rows.size();j++){
            auto S=t.scale*rows[j].n;PairValue v{S,j};
            t.buckets[u64(S%t.modulus)].push_back(v);t.index.emplace(hashwide(S),v);
        }
    }
    std::vector<Case> cases;I largest=0;
    for(I l=0;l<8;l++)for(I r=l;r<8;r++){
        if(l&r)continue;I a=7^l^r;
        I top=max_base((tabs[l].scale+tabs[r].scale)*rows.back().n);
        assert(sixth(top)-sixth(top-1)<=(tabs[l].scale+tabs[r].scale)*rows.back().n);
        assert(sixth(top+1)-sixth(top)>(tabs[l].scale+tabs[r].scale)*rows.back().n);
        largest=std::max(largest,top);cases.push_back({a,l,r,top});
    }
    // The proven maximum is below two million, hence exact sixth powers fit in unsigned 128 bits.
    assert(largest<2000000);
    std::map<std::tuple<I,I,I>,wide> ctl;
    if(control){std::ifstream in(argv[3]);assert(in);I f,l,r,a,i,j;std::string t;
        while(in>>f>>l>>r>>a>>i>>j>>t)ctl.emplace(std::make_tuple(f,l,r),readnum(t));
        assert(ctl.size()==cases.size());}
    std::vector<wide> pw(largest+1);
    std::vector<u64> bit((keymask+1)/64);std::unordered_multimap<u64,I> reverse;
    for(I i=1;i<=largest;i++){pw[i]=sixth(i);u64 h=hashwide(pw[i]);bit[(h&keymask)>>6]|=u64(1)<<(h&63);reverse.emplace(h,i);}
    for(auto&cc:cases){
        auto &L=tabs[cc.left],&R=tabs[cc.right]; const auto &wheelA=wheel[cc.a];
        for(I f=2;f<=cc.Fmax;f++){
            if(std::gcd(f,42u)>1)continue;
            wide G=pw[f];if(control){auto x=ctl.find(std::make_tuple(f,cc.left,cc.right));if(x==ctl.end())continue;G=x->second;assert(G%sixth(42)==pw[f]%sixth(42));}
            auto l=L.buckets.find(u64(G%L.modulus));if(l==L.buckets.end())continue;
            auto r=R.buckets.find(u64(G%R.modulus));if(r==R.buckets.end())continue;
            const auto *b1=&l->second,*b2=&r->second;auto *tab2=&R;
            if(b2->size()<b1->size()){std::swap(b1,b2);tab2=&L;}
            auto finish=[G](auto& v){return std::lower_bound(v.begin(),v.end(),G,[](const PairValue&z,wide t){return z.S<t;});};
            auto e1=finish(*b1),e2=finish(*b2);if(e1==b1->begin()||e2==b2->begin())continue;
            wide minsum=b1->front().S+b2->front().S,maxsum=(e1-1)->S+(e2-1)->S;
            if(minsum>=G)continue;
            I min_a=1,max_a=f-1;
            if(!control){
                const auto f5=pow5(f);wide x=maxsum/f5;if(x<f)min_a=f-I(x);
                x=(minsum+6*f5-1)/(6*f5);if(x>=f)continue;max_a=f-I(x);
            }
            if(min_a>max_a)continue;
            u64 num=0,mod=wheelA.modulus;
            std::array<u64,160> start;assert(wheelA.residues.size()<=start.size());
            for(I i=0;i<wheelA.residues.size();i++){
                u64 root=wheelA.residues[i]*f%mod;
                u64 a=min_a+(root+mod-min_a%mod)%mod;start[i]=a;
                if(a<=max_a)num+=1+(max_a-a)/mod;
            }
            if(!num)continue;
            auto hit=[&](I a,PairValue p,PairValue q){
                if(a>=f || a<min_a || a>max_a || pw[a]+p.S+q.S!=G)return;
                ++cc.hits;
                if(b1!=&l->second)std::swap(p,q);
                std::cout<<(control?"control":"solution")<<" "<<f<<" "<<a<<" "<<cc.left<<" "<<cc.right<<" "<<p.row<<" "<<q.row<<std::endl;
            };
            const u64 n1=e1-b1->begin(),n2=e2-b2->begin();
            if(num<n2){
                cc.by_gap+=num*n1;if(count)continue;
                for(I rr=0;rr<wheelA.residues.size();rr++)for(u64 a=start[rr];a<=max_a;a+=mod){
                    if(pw[a]>=G)continue;auto S=G-pw[a];
                    auto from=std::lower_bound(b1->begin(),e1,S>(e2-1)->S?S-(e2-1)->S:0,[](const PairValue&x,wide z){return x.S<z;});
                    for(auto it=from;it!=e1 && it->S+b2->front().S<=S;++it){
                        auto want=S-it->S;auto [z,end]=tab2->index.equal_range(hashwide(want));
                        for(;z!=end;++z)if(z->second.S==want)hit(a,*it,z->second);
                    }
                }
            }else{
                cc.by_pair+=n1*n2;if(count)continue;
                for(auto it=b1->begin();it!=e1;++it)for(auto jt=b2->begin();jt!=e2;++jt){
                    auto S=it->S+jt->S;if(S>=G)break;wide a6=G-S;auto h=hashwide(a6);
                    if(!(bit[(h&keymask)>>6]>>(h&63)&1))continue;
                    auto [z,end]=reverse.equal_range(h);
                    for(;z!=end;++z)if(pw[z->second]==a6)hit(z->second,*it,*jt);
                }
            }
        }
        std::cerr<<cc.a<<" "<<cc.left<<" "<<cc.right<<" "<<cc.Fmax<<" "<<cc.by_gap<<" "<<cc.by_pair<<" "<<cc.hits<<std::endl;
    }
}
