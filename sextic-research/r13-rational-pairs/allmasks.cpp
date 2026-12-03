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
struct Book{
    std::unordered_map<u64,std::vector<unsigned>> classes;
    std::unordered_multimap<u64,unsigned> exact;
    std::vector<u64> bits;
};
struct Bucket{
    unsigned q,P;wide scale;u64 mod;
    Book book;std::vector<std::array<int,3>> partitions;
    u64 frequencies=0,probes=0,hash_hits=0,exact_hits=0;
};
u64 mix(wide z){u64 v=u64(z)^(u64(z>>64)*0xd1b54a32d192ed03ULL);return (v^(v>>30))*0xbf58476d1ce4e5b9ULL;}
int main(int argc,char**argv){
    if(argc<5||argc>6)return 2;
    unsigned lo=std::stoul(argv[1]),hi=std::stoul(argv[2]),selectQ=std::stoul(argv[3]);
    const std::string mode=argc==6?argv[5]:"run";
    assert(lo<=hi&&hi<=168000);
    std::ifstream in(argv[4]);assert(in);std::string ns;
    std::vector<Record> records;unsigned u,v,d;
    while(in>>ns>>u>>v>>d){auto n=readnum(ns);assert(sixth(u)+sixth(v)==n*sixth(d));records.push_back({n,u,v,d});}
    assert(records.size()==22302);
    std::map<std::pair<unsigned,unsigned>,wide> planted;
    if(mode=="control"){
        std::ifstream ci("unrestricted-control-input.txt");assert(ci);
        unsigned f0,q0,a0,b0,c0,u0,v0,d0;std::string target0,n0;
        while(ci>>f0>>q0>>target0>>a0>>b0>>c0>>n0>>u0>>v0>>d0)
            planted.emplace(std::make_pair(f0,q0),readnum(target0));
        assert(planted.size()==7);
    }
    std::vector<Bucket> parts;
    for(unsigned mask=0;mask<7;mask++){
        unsigned P=(mask&1?2:1)*(mask&2?3:1)*(mask&4?7:1),q=42/P;
        if(selectQ&&selectQ!=q)continue;
        Bucket z{q,P,sixth(P),u64(sixth(q))};z.book.bits.resize((keymask+1)/64);
        for(unsigned i=0;i<records.size();i++){wide n=z.scale*records[i].n;u64 key=u64(n>>6);
            z.book.classes[u64(n%z.mod)].push_back(i);z.book.exact.emplace(key,i);
            z.book.bits[(key&keymask)>>6]|=u64(1)<<(key&63);}
        for(int a=0;a<8;a++)for(int b=a;b<8;b++)for(int c=b;c<8;c++){
            if((a&b)||(a&c)||(b&c)||unsigned(a|b|c)!=mask)continue;z.partitions.push_back({a,b,c});}
        parts.push_back(std::move(z));
    }
    std::array<Roots,8> wheel;for(int i=0;i<8;i++)wheel[i]=build(i);
    std::vector<wide> pow6(hi+1);std::vector<u64> pow_bits((keymask+1)/64);
    std::unordered_multimap<u64,unsigned> power_reverse;
    for(unsigned i=1;i<=hi;i++){
        pow6[i]=sixth(i);u64 h=mix(pow6[i]);pow_bits[(h&keymask)>>6]|=u64(1)<<(h&63);power_reverse.emplace(h,i);}
    for(unsigned f=lo;f<=hi;f++){
        if(std::gcd(f,42u)>1)continue;
        std::array<std::vector<Item>,8> av;
        for(unsigned mask=0;mask<8;mask++){auto vv=bases(f,wheel[mask]);std::sort(vv.begin(),vv.end());for(auto h:vv)av[mask].push_back({h,u64(pow6[h]>>6)});}
        for(auto &z:parts){
            wide goal=pow6[f];
            if(mode=="control"){auto ctl=planted.find({f,z.q});if(ctl==planted.end())continue;goal=ctl->second;assert(goal%sixth(42)==pow6[f]%sixth(42));}
            const u64 head=u64(goal>>6);
            auto it=z.book.classes.find(u64(goal%z.mod));if(it==z.book.classes.end())continue;
            const auto&ids=it->second;
            auto report=[&](unsigned a,unsigned b,unsigned c,unsigned k){
                const auto&row=records[k];
                if(pow6[a]+pow6[b]+pow6[c]+z.scale*row.n!=goal)return;
                if(std::gcd(std::gcd(f,a),std::gcd(b,c))!=1)return;
                ++z.exact_hits;
                std::cout<<(mode=="control"?"control ":"solution ")<<f<<" "<<a<<" "<<b<<" "<<c<<" "<<z.P<<" "<<decimal(row.n)<<" "<<row.u<<" "<<row.v<<" "<<row.d<<std::endl;
            };
            const auto pos=std::lower_bound(ids.begin(),ids.end(),goal,[&](unsigned i,wide w){return z.scale*records[i].n<w;});
            unsigned klen=pos-ids.begin();if(!klen)continue;
            for(auto par:z.partitions){
                std::stable_sort(par.begin(),par.end(),[&](int a,int b){return av[a].size()<av[b].size();});
                int s=par[0],t=par[1],w=par[2];
                const auto&last=av[w];
                u64 first=u64(av[s].size())*av[t].size();
                bool targets=(klen*2<u64(last.size()));
                z.probes+=first*(targets?klen:last.size());z.frequencies+=klen;
                if(mode=="count")continue;
                for(auto a:av[s])for(auto b:av[t]){
                    if(s==t&&a.base>b.base)continue;
                    wide cost=pow6[a.base]+pow6[b.base];if(cost>=goal)continue;
                    if(targets){
                        for(auto at=ids.begin();at!=pos;++at){
                            wide n=z.scale*records[*at].n;if(n>=goal-cost)break;
                            wide rem=goal-cost-n;u64 h=mix(rem);
                            if(!(pow_bits[(h&keymask)>>6]>>(h&63)&1))continue;
                            auto [x,end]=power_reverse.equal_range(h);
                            for(;x!=end;++x){
                                unsigned c=x->second;if(c>=f||pow6[c]!=rem)continue;
                                if((s==w&&a.base>c)||(t==w&&b.base>c))continue;
                                if(!std::binary_search(last.begin(),last.end(),Item{c,0},[](auto a,auto b){return a.base<b.base;}))continue;
                                ++z.hash_hits;report(a.base,b.base,c,*at);
                            }
                        }
                    }else{
                        u64 start=head-a.low-b.low;
                        unsigned low=std::max(s==w?a.base:0,t==w?b.base:0);
                        auto firstc=std::lower_bound(last.begin(),last.end(),low,[](const Item &i,unsigned k){return i.base<k;});
                        for(auto c=firstc;c!=last.end();++c){
                            u64 key=start-c->low;
                            if(!(z.book.bits[(key&keymask)>>6]>>(key&63)&1))continue;
                            auto [x,end]=z.book.exact.equal_range(key);
                            for(;x!=end;++x){++z.hash_hits;report(a.base,b.base,c->base,x->second);}
                        }
                    }
                }
            }
        }
    }
    for(auto&z:parts)std::cerr<<z.q<<" "<<z.P<<" "<<z.probes<<" "<<z.frequencies<<" "<<z.hash_hits<<" "<<z.exact_hits<<"\n";
}
