// Include exactly the production definitions so the cached bitsets are tested.
#define main unused_census_entry
#include "search.cpp"
#undef main
int main() {
    const unsigned candidates[] = {1000003,1050001,2020589};
    PairTable shortRemainders(16);
    Solver solver(shortRemainders,maxBase);
    for (auto f : candidates) {
        auto target=sixth(f);
        for (unsigned mask=1; mask<=7; ++mask) {
            auto roots=solver.candidates(target,f-1,mask);
            size_t k=0;
            for (unsigned x=1; x<f; ++x) {
                bool good=true;
                for(unsigned j=0;j<3;++j) {
                    if(mask&(1U<<j))
                        good &= (x%primes[j] && solver.powers[x]%mods[j]==target%mods[j]);
                    else good &= x%primes[j]==0;
                }
                if(good) {
                    if(k==roots.size() || roots[k].x!=x)throw std::runtime_error("direct CRT list");
                    ++k;
                }
            }
            if(k!=roots.size())throw std::runtime_error("extra CRT candidate");
            if(mask!=1)continue;
            // Rebuild from scratch on the short prefix; compare retained indices,
            // including half-open, non-aligned high and low endpoints.
            std::vector<U> q;
            for(const auto& x:roots)q.push_back(x.quot);
            MaskIndex fresh;fresh.build(q,2);
            for(unsigned n=0;n<130;++n){
                U whole=sixth(f-n)/solver.unit;
                auto start=q.size()*n/131, end=q.size()-(n%17);
                std::vector<size_t> a,b;
                auto add=[&](auto& list){return [&](size_t k){list.push_back(k);return false;};};
                fresh.visit(whole,start,end,add(a));
                solver.evenException[target%64].visit(whole,start,end,add(b));
                if(a!=b)throw std::runtime_error("cached prefix index");
            }
        }
        std::cout<<"all seven CRT masks and 130 cached-prefix queries at f="<<f<<" verified\n";
    }
    for(int b=0;b<5;++b){
        Tuple planted{};
        unsigned i=0;
        for(;i<3 && partitions[b][i];++i){
            unsigned x=42;
            for(unsigned j=0;j<3;j++)if(partitions[b][i]&(1U<<j))x/=primes[j];
            // Calling primitive on an arbitrary planted sum bypasses the
            // Euler target restriction, while exercising the full search.
            if(i==0)x*=1+42*((1029000/x-1)/42);
            planted[i]=x;
        }
        for(unsigned k=i;k<5;k++)planted[k]=42*(3+k-i);
        U target=0;for(auto x:planted)target+=sixth(x);
        auto largest=*std::max_element(planted.begin(),planted.end());
        Stats stats;
        auto hit=solver.primitive(target,largest,stats,b);
        if(!hit)throw std::runtime_error("missing high planted five-term target");
        U total=0;
        for(auto x:*hit)total+=sixth(x);
        if(total!=target)throw std::runtime_error("bad high planted five-term target");
        std::cout<<"high positive partition "<<b<<" largest="<<largest<<" verified\n";
    }
    return 0;
}
