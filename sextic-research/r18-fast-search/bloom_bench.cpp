#define main census_entry
#include "search.cpp"
#undef main
#include <ctime>

struct Entry {uint64_t *word;uint64_t fp;};
static Entry compute(std::vector<uint64_t>& bloom,U value) {
    auto h=PairTable::hash(value);return {&bloom[(h>>24)&(bloom.size()-1)],PairTable::fingerprint(h)};
}
static std::vector<uint64_t> make(const std::vector<U>& powers,unsigned ahead) {
    size_t n=powers.size(); std::vector<uint64_t> bloom(std::bit_ceil((n*(n+1)/2+7)/8));
    std::vector<Entry> pending(ahead);
    for(size_t y=0;y<n;y++) {
        const auto py=powers[y];
        if(!ahead){for(size_t i=0;i<=y;i++){auto e=compute(bloom,py+powers[i]);*e.word|=e.fp;}continue;}
        for(size_t i=0;i<=y;i++) {
            Entry next=compute(bloom,py+powers[i]);
            __builtin_prefetch(next.word,1,1);
            if(i>=ahead){auto old=pending[i&(ahead-1)];*old.word|=old.fp;}
            pending[i&(ahead-1)]=next;
        }
        for(size_t i=y+1>ahead?y+1-ahead:0;i<=y;i++){auto e=pending[i&(ahead-1)];*e.word|=e.fp;}
    }
    return bloom;
}
int main(int argc,char**argv){unsigned n=std::stoi(argv[1]);std::vector<U> powers(n);for(unsigned i=0;i<n;i++)powers[i]=sixth(i+1);
    std::vector<uint64_t> reference;
    for(int k=2;k<argc;k++){unsigned ahead=std::stoi(argv[k]);double t=std::clock();auto bloom=make(powers,ahead);double elapsed=(std::clock()-t)/CLOCKS_PER_SEC;
        if(!reference.empty()&&reference!=bloom)return 2;if(reference.empty())reference=std::move(bloom);std::cout<<n<<' '<<ahead<<' '<<elapsed<<'\n'<<std::flush;}
}
