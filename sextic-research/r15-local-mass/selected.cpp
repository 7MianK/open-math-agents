#define main original_search_main
#include "../r14-unrestricted/search.cpp"
#undef main

int main(){
    std::vector<unsigned> targets;
    unsigned f;
    std::string numerator,denominator;
    while(std::cin>>f>>numerator>>denominator){
        if(f<2||f>maxBase)return 2;
        targets.push_back(f);
    }
    if(targets.empty())return 2;
    unsigned limit=*std::max_element(targets.begin(),targets.end());
    PairTable pairs((limit-1)/42);
    Solver solver(pairs,limit);
    for(auto rhs:targets){
        Stats stat;
        auto repr=solver.solve(rhs,stat);
        std::cout<<rhs<<(repr?" FOUND":" NONE");
        for(auto k:stat.assignments)std::cout<<" "<<k;
        if(repr)for(auto x:*repr)std::cout<<" "<<x;
        std::cout<<"\n"<<std::flush;
        if(repr)return 0;
    }
}
