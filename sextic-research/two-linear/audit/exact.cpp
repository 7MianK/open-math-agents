// Independent word-window sieve. Input: decimal n, x, y, z per row. Put
// x=y=z=0 for a census row; otherwise the planted positive tuple must return.
#include <algorithm>
#include <bit>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using U=unsigned __int128;
U power(unsigned n){U v=U(n)*n*n;return v*v;}
U decimal(const std::string& s){U n=0;for(char c:s)n=n*10+c-'0';return n;}
const unsigned zm[]={64,81,49,13,19,31,37,43,61,67,73,79,97,103,109,127,139,151,157,163,181,193,199,211,223,229,241,271,277,283,307,313,331,337,349,367,373,379,397,169,361,121,529};
const unsigned ym[]={13,19,31,37,43,7,61,73,79,97,109,127,151,163,181,193,211,229,241,271};
struct Screen{
    unsigned m;
    std::vector<uint64_t> values;
    Screen(unsigned m,bool two):m(m),values(m*m){
        std::vector<unsigned> power6(m); std::vector<bool> rest(m);
        for(unsigned i=0;i<m;i++)power6[i]=power(i)%m;
        if(two){for(auto a:power6)for(auto b:power6)rest[(a+b)%m]=true;}
        else for(auto a:power6)rest[a]=true;
        for(unsigned goal=0;goal<m;goal++){
            auto bit=[&](unsigned i){return bool(rest[(goal+m-power6[i%m])%m]);};
            uint64_t word=0;
            for(unsigned k=0;k<64;k++)if(bit(k))word|=uint64_t(1)<<k;
            for(unsigned ix=0;ix<m;ix++){
                values[goal*m+ix]=word;
                word=(word>>1)|(uint64_t(bit(ix+64))<<63);
            }
        }
    }
};
template<class Fn>
void visit(U target,unsigned low,unsigned high,const std::vector<Screen>& screens,Fn fn){
    if(high<low)return;
    std::vector<const uint64_t*> tables;
    for(auto& s:screens)tables.push_back(&s.values[size_t(target%s.m)*s.m]);
    for(unsigned start=low;start<=high;start+=64){
        uint64_t bits=~uint64_t(0);
        if(high-start<63)bits=(uint64_t(1)<<(high-start+1))-1;
        for(unsigned j=0;j<screens.size() && bits;j++)bits&=tables[j][start%screens[j].m];
        while(bits){unsigned i=std::countr_zero(bits);bits&=bits-1;fn(start+i);}
    }
}
struct Row{U n;unsigned x,y,z;};
int main(){
    std::vector<Row> rows;
    std::string raw;unsigned x,y,z;
    while(std::cin>>raw>>x>>y>>z)rows.push_back({decimal(raw),x,y,z});
    U maximum=0;for(auto r:rows)maximum=std::max(maximum,r.n);
    std::vector<U> powers{0};for(unsigned v=1;power(v)<=maximum;v++)powers.push_back(power(v));
    std::vector<Screen> zfilter,yfilter;for(auto m:zm)zfilter.emplace_back(m,true);for(auto m:ym)yfilter.emplace_back(m,false);
    auto ceiling_index=[&](U n){return unsigned(std::lower_bound(powers.begin(),powers.end(),n)-powers.begin());};
    auto floor_index=[&](U n){return unsigned(std::upper_bound(powers.begin(),powers.end(),n)-powers.begin()-1);};
    uint64_t census=0,third=0,second=0,hits=0,plants=0;
    for(auto r:rows){
        bool planted=r.x>0;bool recovered=false;if(!planted)++census;
        unsigned lo=ceiling_index((r.n+2)/3),hi=floor_index(r.n);
        visit(r.n,lo,hi,zfilter,[&](unsigned z){
            U t=r.n-powers[z];if(!t)return;if(!planted)++third;
            unsigned bottom=ceiling_index((t+1)/2),top=std::min(z,floor_index(t-1));
            visit(t,bottom,top,yfilter,[&](unsigned y){
                if(!planted)++second;
                U x6=t-powers[y];auto it=std::lower_bound(powers.begin()+1,powers.begin()+y+1,x6);
                if(it!=powers.begin()+y+1 && *it==x6){
                    unsigned x=it-powers.begin();if(!planted)++hits;
                    if(x==r.x && y==r.y && z==r.z)recovered=true;
                }
            });
        });
        if(planted){if(!recovered)throw std::runtime_error("planted tuple was lost");++plants;}
    }
    std::cout<<"census_rows="<<census<<" z_candidates="<<third<<" y_candidates="<<second<<" hits="<<hits<<" planted_tuples_recovered="<<plants<<'\n';
}
