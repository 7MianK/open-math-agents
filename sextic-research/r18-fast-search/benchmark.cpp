#define main census_entry
#ifndef ENGINE
#define ENGINE "search.cpp"
#endif
#include ENGINE
#undef main
#include <ctime>
static double cpu() { return double(std::clock())/CLOCKS_PER_SEC; }
int main(int argc,char**argv) {
    if(argc<3)return 2;
    unsigned lo=std::stoul(argv[1]),hi=std::stoul(argv[2]);
    double t=cpu();
    PairTable pairs((hi-1)/42); Solver solver(pairs,hi);
    std::cerr<<"build CPU "<<cpu()-t<<'\n';
    for(int j=0; j<(argc>3?std::stoi(argv[3]):1); ++j) {
        t=cpu();std::array<uint64_t,5> counts{};
        for (unsigned f=lo;f<=hi;++f){Stats st;auto hit=solver.solve(f,st);if(hit)std::cout<<"FOUND ";std::cout<<f;
            for(unsigned b=0;b<5;++b){counts[b]+=st.assignments[b];std::cout<<' '<<st.assignments[b];}
            if(hit)for(auto x:*hit)std::cout<<' '<<x;std::cout<<'\n';}
        std::cerr<<"search CPU "<<cpu()-t<<" counts";for(auto c:counts)std::cerr<<' '<<c;std::cerr<<'\n';
    }
}
