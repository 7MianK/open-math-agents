#define main census_entry
#include "search.cpp"
#undef main
#include <random>

int main() {
    std::mt19937_64 rng(9371498);
    auto wide=[&]() -> U { return (U(rng()>>2)<<64) | rng(); };
    size_t checked=0,entries=0;
    for(unsigned frequency : {1,2,4}) {
        std::vector<U> values;
        for(unsigned i=0;i<1031;i++)values.push_back(i%frequency?sixth(i+11):wide());
        for(unsigned k=1;k<=3;k++){
            MaskIndex idx;idx.build(values,k);
            std::array<std::vector<bool>,screens.size()> allowed;
            for(size_t j=0;j<screens.size();++j){
                unsigned m=screens[j];std::vector<bool> v(m);v[0]=true;
                for(unsigned t=0;t<k;++t){std::vector<bool> next(m);
                    for(unsigned r=0;r<m;++r)if(v[r])for(unsigned x=0;x<m;++x)next[(r+sixth(x))%m]=true;
                    v=std::move(next);
                }allowed[j]=std::move(v);
            }
            for(unsigned z=0;z<450;++z){
                U s=wide();size_t planted=values.size();
                if(z%3==0){planted=rng()%values.size();s=values[planted];for(unsigned t=0;t<k;++t)s+=sixth(1+rng()%200);}
                size_t lo=rng()%values.size(),hi=rng()%(values.size()+1);if(lo>hi)std::swap(lo,hi);
                if(z<12){size_t edge[]={0,1,63,64,65,510,511,512,513,1023,1024,1030};lo=edge[z];hi=values.size();}
                std::vector<size_t> direct,found;
                for(size_t i=lo;i<hi;++i){bool ok=true;for(size_t j=0;j<screens.size()&&ok;++j){
                    unsigned m=screens[j];ok=allowed[j][(unsigned(s%m)+m-unsigned(values[i]%m))%m];
                }if(ok)direct.push_back(i);}
                if(idx.visit(s,lo,hi,[&](size_t i){found.push_back(i);return false;}))return 3;
                if(found!=direct)throw std::runtime_error("modular index differs from direct arithmetic");
                if(lo<=planted&&planted<hi&&!std::binary_search(found.begin(),found.end(),planted))return 4;
                if(!direct.empty()){size_t earliest=0;bool yes=idx.visit(s,lo,hi,[&](size_t i){earliest=i;return true;});
                    if(!yes||earliest!=direct.front())return 5;}
                checked++;entries+=found.size();
            }
        }
    }
    std::cout<<checked<<" modular index ranges match independent 128-bit residue arithmetic, "<<entries<<" accepted indices; earliest-match order agrees.\n";
}
