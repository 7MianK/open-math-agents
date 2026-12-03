// Exact search for positive sixth powers summing to a given sixth power.
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <vector>
using U = unsigned __int128;
using Tuple = std::array<unsigned,5>;
static U sixth(unsigned x) { U t=U(x)*x*x; return t*t; }
constexpr unsigned primes[]={2,3,7}, mods[]={64,729,117649};
static constexpr unsigned partitions[5][3]={{7,0,0},{1,6,0},{2,5,0},{4,3,0},{1,2,4}};

struct Stats { uint64_t assignments[5]{}; };

struct PairTable {
    std::vector<U> powers, sums;
    std::array<std::array<bool,512>,6> possible{};
    const std::array<unsigned,6> moduli{64,81,49,13,19,31};
    explicit PairTable(unsigned n) : powers(n+1) {
        for(unsigned i=1;i<=n;i++) powers[i]=sixth(i);
        sums.reserve(uint64_t(n)*(n+1)/2);
        for(unsigned y=1;y<=n;y++) for(unsigned x=1;x<=y;x++)
            sums.push_back(powers[x]+powers[y]);
        std::sort(sums.begin(),sums.end());
        for(unsigned m=0;m<moduli.size();m++) {
            unsigned mod=moduli[m]; std::vector<unsigned> residues;
            for(unsigned i=0;i<mod;i++) residues.push_back(unsigned(sixth(i)%mod));
            for(auto a:residues) for(auto b:residues) possible[m][(a+b)%mod]=true;
        }
    }
    bool pair(U s) const {
        // Sixth powers modulo 7 and 9 are 0 or 1. Testing two very cheap
        // moduli before the remaining residue screens saves random reads.
        if(s%7>2 || s%9>2) return false;
        for(unsigned j=0;j<moduli.size();j++)
            if(!possible[j][unsigned(s%moduli[j])]) return false;
        return std::binary_search(sums.begin(),sums.end(),s);
    }
    std::pair<unsigned,unsigned> recoverPair(U s) const {
        for(unsigned x=1;x<powers.size() && powers[x]*2<=s;x++) {
            auto p=std::lower_bound(powers.begin()+x,powers.end(),s-powers[x]);
            if(p!=powers.end() && *p==s-powers[x]) return {x,unsigned(p-powers.begin())};
        }
        throw std::runtime_error("pair not represented");
    }
    std::optional<std::vector<unsigned>> represent(unsigned count,U s) const {
        if(count==2) {
            if(!pair(s)) return {};
            auto [x,y]=recoverPair(s); return std::vector<unsigned>{x,y};
        }
        if(count==3) {
            // Sort the three bases; at least one base has 3*x^6 <= s.
            for(unsigned x=1;x<powers.size() && powers[x]*3<=s;x++) {
                if(!pair(s-powers[x])) continue;
                auto [y,z]=recoverPair(s-powers[x]);
                return std::vector<unsigned>{x,y,z};
            }
            return {};
        }
        if(count!=4) throw std::runtime_error("unexpected number of common terms");
        // Two pointers in the sorted multiset of all pair sums, allowing
        // equality of all four bases and allowing reuse of a pair.
        size_t lo=0,hi=std::upper_bound(sums.begin(),sums.end(),s)-sums.begin();
        if(!hi) return {};
        --hi;
        while(lo<=hi) {
            U v=sums[lo]+sums[hi];
            if(v<s) ++lo;
            else if(v>s) { if(!hi) break; --hi; }
            else {
                auto [a,b]=recoverPair(sums[lo]); auto [c,d]=recoverPair(sums[hi]);
                return std::vector<unsigned>{a,b,c,d};
            }
        }
        return {};
    }
};

struct Solver {
    const PairTable& pairs;
    std::vector<U> powers;
    std::vector<uint8_t> masks;
    std::array<std::vector<unsigned>,3> residue;
    const U unit=sixth(42);
    explicit Solver(const PairTable& p,unsigned limit) : pairs(p),powers(limit+1),masks(limit+1) {
        for(unsigned j=0;j<3;j++) {
            residue[j].resize(mods[j]);
            for(unsigned x=0;x<mods[j];x++) residue[j][x]=unsigned(sixth(x)%mods[j]);
        }
        for(unsigned x=1;x<=limit;x++) {
            powers[x]=sixth(x);
            for(unsigned j=0;j<3;j++) if(x%primes[j]) masks[x]|=1<<j;
        }
    }
    std::optional<Tuple> primitive(U target,unsigned limit,Stats& stats,int onlyPartition=-1) const {
        std::array<std::vector<unsigned>,8> candidates;
        std::array<unsigned,3> rem;
        for(unsigned j=0;j<3;j++) rem[j]=unsigned(target%mods[j]);
        for(unsigned x=1;x<=limit && powers[x]<target;x++) {
            unsigned m=masks[x];
            if(!m) continue;
            bool ok=true;
            for(unsigned j=0;j<3;j++) if((m&(1<<j)) && residue[j][x%mods[j]]!=rem[j]) {ok=false;break;}
            if(ok) candidates[m].push_back(x);
        }
        Tuple term{};
        for(int b=0;b<5;b++) {
            if(onlyPartition!=-1 && onlyPartition!=b) continue;
            auto walk=[&](auto&& self,unsigned i,U left)->std::optional<Tuple> {
                if(i<3 && partitions[b][i]) {
                    for(unsigned x:candidates[partitions[b][i]]) {
                        if(powers[x]>=left) break;
                        term[i]=x;
                        if(auto h=self(self,i+1,left-powers[x])) return h;
                    }
                    return {};
                }
                ++stats.assignments[b];
                if(left%unit) throw std::runtime_error("exceptional congruence invariant");
                U norm=left/unit;
                if(auto rest=pairs.represent(5-i,norm)) {
                    for(unsigned j=0;j<rest->size();j++) term[i+j]=42*(*rest)[j];
                    auto result=term;std::sort(result.begin(),result.end());
                    U sum=0; for(auto x:result) sum+=sixth(x);
                    if(sum!=target || !result.front()) throw std::runtime_error("wrong output");
                    return result;
                }
                return {};
            };
            if(auto found=walk(walk,0,target)) return found;
        }
        return {};
    }
    std::optional<Tuple> solve(unsigned f, Stats& stats) const {
        unsigned reduced=f, factor=1;
        for(unsigned p:primes) while(reduced%p==0){reduced/=p;factor*=p;}
        auto result=primitive(sixth(reduced),reduced-1,stats);
        if(result) for(auto& x:*result) x*=factor;
        return result;
    }
};

static void selfTest(){
    PairTable pairs(7); Solver solver(pairs,295);
    for(unsigned count=2;count<=4;count++) {
        std::vector<U> all;
        auto generate=[&](auto&& self,unsigned k,unsigned base,U sum)->void {
            if(k==count){all.push_back(sum);return;}
            for(unsigned x=base;x<=7;x++) self(self,k+1,x,sum+sixth(x));
        };
        generate(generate,0,1,0);std::sort(all.begin(),all.end());
        for(U s:all) for(int shift=-1;shift<=1;shift++){
            U test=s+shift;
            bool ref=std::binary_search(all.begin(),all.end(),test);
            if(solver.pairs.represent(count,test).has_value()!=ref) throw std::runtime_error("remainder self-test");
        }
    }
    for(int b=0;b<5;b++){
        U target=0;unsigned i=0;
        for(;i<3 && partitions[b][i];i++) {
            unsigned x=42;
            for(unsigned j=0;j<3;j++) if(partitions[b][i]&(1<<j)) x/=primes[j];
            target+=sixth(x);
        }
        for(unsigned j=i;j<5;j++)target+=sixth(42*(j-i+1));
        Stats stats;
        if(!solver.primitive(target,294,stats,b)) throw std::runtime_error("positive partition self-test");
    }
    for(unsigned f=1;f<=45;f++){
        bool exists=false;U target=sixth(f);
        auto brute=[&](auto&& self,unsigned k,unsigned base,U sum)->void {
            if(k==5){exists|=sum==target;return;}
            for(unsigned x=base;x<f && sum+(5-k)*sixth(x)<=target;x++)
                self(self,k+1,x,sum+sixth(x));
        };
        brute(brute,0,1,0);Stats stats;
        if(solver.solve(f,stats).has_value()!=exists)throw std::runtime_error("brute RHS self-test");
    }
    std::cout<<"Self-tests passed: exact 2/3/4-term sums, five positive synthetic partition cases, independent brute force for f=1..45.\n";
}
int main(int argc,char**argv){
    if(argc==2 && std::string(argv[1])=="--self-test"){selfTest();return 0;}
    if(argc!=3) { std::cerr<<"usage: search first last (inclusive), or search --self-test\n";return 2;}
    unsigned long first=std::stoul(argv[1]), last=std::stoul(argv[2]);
    // Ensures all sixth powers and every auxiliary sum fit unsigned __int128.
    if(first<1 || first>last || last>1000000) return 2;
    auto start=std::chrono::steady_clock::now();
    PairTable table((last-1)/42);Solver solver(table,last);
    std::cout<<"first="<<first<<" last="<<last<<" pair_sums="<<table.sums.size()<<"\n"<<std::flush;
    for(unsigned f=first;f<=last;f++) {
        Stats stats;
        auto hit=solver.solve(f,stats);
        std::cout<<"f="<<f<<(hit?" FOUND":" NONE")<<" partitions";
        for(auto n:stats.assignments)std::cout<<" "<<n;
        if(hit) for(auto x:*hit)std::cout<<" "<<x;
        std::cout<<"\n"<<std::flush;
        if(hit)return 0;
    }
    std::cout<<"complete seconds="<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<"\n";
}
