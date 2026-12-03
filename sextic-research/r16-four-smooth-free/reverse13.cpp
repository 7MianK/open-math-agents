#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <gmpxx.h>

constexpr int H=4826809, L=13*H, wheel=19*37*43;
constexpr std::array<int,22> mods={64,729,49,19,37,61,67,73,79,97,103,109,127,139,151,157,163,181,193,199,211,241};
using Residues=std::array<int,mods.size()>;
struct Base {mpz_class n,pow;int r,mask,wr;Residues local;};
struct Pair {uint16_t i,j,wr,mask;};
int red(const mpz_class& n,int p){return int(mpz_fdiv_ui(n.get_mpz_t(),p));}
mpz_class six(mpz_class x){mpz_class ret;mpz_pow_ui(ret.get_mpz_t(),x.get_mpz_t(),6);return ret;}
int index(int residue){return (residue+2)/13%H;}
int main(int argc,char**argv){
    if(argc<2)return 2;
    int e=std::atoi(argv[1]);
    mpz_class F;mpz_ui_pow_ui(F.get_mpz_t(),13,e);
    mpz_class target=six(F);
    bool findplant=argc==3;
    if(argc==4)target=mpz_class(argv[3]);
    if(red(target,L))throw std::runtime_error("target must be zero modulo 13^7");
    std::vector<Base> pos,neg;
    for(mpz_class t=1;t<F;t*=2)for(mpz_class s=t;s<F;s*=3)for(mpz_class x=s;x<F;x*=7){
        auto P=six(x);
        if(P>=target)continue;
        int mask=0;
        for(auto [p,bit]:{std::pair{2,1},{3,2},{7,4}})if(red(x,p)){
            mpz_class pp=six(p);
            if(red(P-target,pp.get_ui())){mask=-1;break;}
            mask|=bit;
        }
        if(mask<0)continue;
        Residues local;for(int j=0;j<(int)mods.size();++j)local[j]=red(P,mods[j]);
        int r=red(P,L);
        (r%13==1?pos:neg).push_back({x,P,r,mask,red(P,wheel),local});
    }
    if(neg.size()>65535)throw std::runtime_error("indices too large");
    std::vector<char> wheel_ok(wheel);
    for(int a=0;a<wheel;++a){int64_t u=int64_t(a)*a%wheel*a%wheel;wheel_ok[u*u%wheel]=1;}
    int targetwheel=red(target,wheel);
    std::vector<uint32_t> offsets(H+1);
    auto pairs=[&](auto fn){
       for(unsigned i=0;i<neg.size();++i)for(unsigned j=i;j<neg.size();++j)
          if(!(neg[i].mask&neg[j].mask))fn(i,j,index((neg[i].r+neg[j].r)%L));
    };
    pairs([&](unsigned i,unsigned j,int k){++offsets[k+1];});
    for(int j=0;j<H;++j)offsets[j+1]+=offsets[j];
    std::vector<Pair> buckets(offsets.back());auto cursor=offsets;
    pairs([&](unsigned i,unsigned j,int k){buckets[cursor[k]++]={uint16_t(i),uint16_t(j),uint16_t((neg[i].wr+neg[j].wr)%wheel),uint16_t(neg[i].mask|neg[j].mask)};});
    cursor.clear();cursor.shrink_to_fit();
    std::array<std::vector<bool>,mods.size()> sixth;
    Residues rt;
    for(int i=0;i<(int)mods.size();++i){
       int m=mods[i];sixth[i].resize(m);rt[i]=red(target,m);
       for(int j=0;j<m;++j){
          int h=(int64_t)j*j%m*j%m;
          sixth[i][(int64_t)h*h%m]=true;
       }
    }
    uint64_t tests=0,exact=0,hits=0;
    for(unsigned i=0;i<pos.size();++i)for(unsigned j=i;j<pos.size();++j){
        int mask=pos[i].mask|pos[j].mask;
        if(pos[i].mask&pos[j].mask)continue;
        int wr=(2*wheel+targetwheel-pos[i].wr-pos[j].wr)%wheel;
        Residues rem;
        for(size_t h=0;h<mods.size();++h)rem[h]=rt[h]+4*mods[h]-pos[i].local[h]-pos[j].local[h];
        for(int want:{0,H,L-H}){
            int r=(2*L+want-pos[i].r-pos[j].r)%L;int k=index(r);
            for(uint32_t b=offsets[k];b<offsets[k+1];++b){
                const auto& pair=buckets[b];
                if(mask&pair.mask)continue;
                ++tests;
                if(!findplant && !wheel_ok[wr>=pair.wr?wr-pair.wr:wr+wheel-pair.wr])continue;
                const auto& A=neg[pair.i];const auto& B=neg[pair.j];
                if(findplant && want==0 && (mask|A.mask|B.mask)==0){
                    mpz_class X=169,N=pos[i].pow+pos[j].pow+A.pow+B.pow+six(X);
                    std::cout<<"plant "<<pos[i].n<<" "<<pos[j].n<<" "<<A.n<<" "<<B.n<<" "<<X<<" "<<N<<"\n";return 0;
                }
                bool good=true;
                for(size_t h=0;h<mods.size();++h){
                    if(!sixth[h][(rem[h]-A.local[h]-B.local[h])%mods[h]]){good=false;break;}
                }
                if(!good)continue;
                ++exact;
                mpz_class v=target-pos[i].pow-pos[j].pow-A.pow-B.pow;
                if(v<=0)continue;
                mpz_class root;
                if(mpz_root(root.get_mpz_t(),v.get_mpz_t(),6)){
                  ++hits;
                  std::cout<<"HIT "<<pos[i].n<<" "<<pos[j].n<<" "<<A.n<<" "<<B.n<<" "<<root<<"\n";
                }
            }
        }
    }
    std::cout<<"e "<<e<<" F "<<F<<" positive/negative bases "<<pos.size()<<" "<<neg.size()<<" bucket pairs "<<buckets.size()
             <<" compatible quadruples "<<tests<<" exact-root targets "<<exact<<" hits "<<hits<<"\n";
}
