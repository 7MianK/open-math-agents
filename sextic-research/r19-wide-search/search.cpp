// Exact five-positive-sixth-powers search. Compile with C++20.
#ifdef __AVX512F__
#include <immintrin.h>
#endif
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <charconv>
#include <string_view>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>
using U = unsigned __int128;
using Tuple = std::array<unsigned,5>;
constexpr unsigned maxBase = 3000000;
constexpr uint64_t radix = UINT64_C(5489031744); // 42^6
constexpr unsigned maxBloomMiB = 2048;

// Small bases, including every normalized remainder base, fit in 128 bits.
static constexpr U sixth(unsigned x) {
    U cube=U(x)*x*x;
    if(cube && cube>~U(0)/cube)throw std::overflow_error("sixth power exceeds 128 bits");
    return cube*cube;
}
static_assert(sixth(42)==radix && 5*sixth(maxBase/42)<(U(1)<<100));

// Exact nonnegative outer arithmetic in radix 42^6. The largest quotient
// is below 2^100, including a sum of five maximum-size input powers.
struct Outer {
    U quotient;
    uint64_t residue;

    Outer() : quotient(0), residue(0) {}
    Outer(U small) : quotient(small/radix), residue(small%radix) {}
    Outer(U q,uint64_t r) : quotient(q),residue(r) {}
    auto operator<=>(const Outer&) const = default;

    static Outer power(unsigned x) {
        U cube=U(x)*x*x;
        U a=cube/radix,b=cube%radix,square=b*b;
        return {a*a*radix+2*a*b+square/radix,uint64_t(square%radix)};
    }
    Outer operator-(const Outer& other) const {
        if(*this<other)throw std::underflow_error("negative outer subtraction");
        bool borrow=residue<other.residue;
        return {quotient-other.quotient-borrow,residue+(borrow?radix:0)-other.residue};
    }
    Outer& operator+=(const Outer& other) {
        residue+=other.residue;
        quotient+=other.quotient;
        if(residue>=radix){residue-=radix;quotient++;}
        return *this;
    }
};
static_assert(maxBase<(1U<<22) && radix>(UINT64_C(1)<<32));
constexpr unsigned primes[]={2,3,7}, mods[]={64,729,117649};
static_assert(radix==uint64_t(mods[0])*mods[1]*mods[2]);
static constexpr unsigned partitions[5][3]={{7,0,0},{1,6,0},{2,5,0},{4,3,0},{1,2,4}};
struct Stats {uint64_t assignments[5]{};};
using Result=std::optional<std::vector<unsigned>>;
constexpr std::array<unsigned,15> screens{64,81,49,13,19,31,37,43,61,67,73,79,109,139,223};

// At modulus m, each table row marks exactly those i for which target-values[i]
// is a sum of k sixth powers modulo m. All rows for a universal screen are skipped.
struct MaskIndex {
    std::array<std::vector<uint64_t>,screens.size()> table;
    std::array<std::vector<unsigned char>,screens.size()> present;
    size_t words=0;
    void build(const std::vector<U>& values,unsigned k) {
        words=((values.size()+511)/512)*8;
        for(size_t j=0;j<screens.size();j++) {
            unsigned m=screens[j]; std::vector<bool> allowed(m),next(m);
            std::vector<unsigned> powers;
            for(unsigned x=0;x<m;x++) {unsigned v=sixth(x)%m;if(!allowed[v])powers.push_back(v);allowed[v]=true;}
            for(unsigned n=1;n<k;n++) {std::fill(next.begin(),next.end(),false);for(unsigned r=0;r<m;r++)if(allowed[r])for(auto v:powers)next[(r+v)%m]=true;allowed.swap(next);}
            std::vector<unsigned> residues;for(unsigned v=0;v<m;v++)if(allowed[v])residues.push_back(v);
            auto& rows=table[j];rows.clear();present[j].clear();
            if(residues.size()==m)continue;
            rows.assign(m*words,0);present[j].assign(m,0);
            // Transpose the bits grouped by the value residue, then merge whole
            // words. This keeps construction inexpensive for the larger screens.
            std::vector<uint64_t> origin(m*words);std::vector<unsigned> used;
            std::vector<bool> known(m);
            for(size_t i=0;i<values.size();i++) {
                unsigned v=values[i]%m;origin[v*words+i/64]|=UINT64_C(1)<<(i%64);
                if(!known[v]){used.push_back(v);known[v]=true;}
            }
            for(unsigned v:used)for(unsigned left:residues){unsigned r=(v+left)%m;present[j][r]=1;
                for(size_t w=0;w<words;++w)rows[r*words+w]|=origin[v*words+w];}
        }
    }
    template<size_t J> bool select(U target, std::array<const uint64_t*,screens.size()>& rows, unsigned& used) const {
        if(table[J].empty())return true;
        constexpr unsigned m=screens[J];
        constexpr uint64_t highWeight=(U(1)<<64)%m;
        unsigned r=(uint64_t(target)%m+(uint64_t(target>>64)%m)*highWeight)%m;
        if(!present[J][r])return false;
        rows[used++]=table[J].data()+r*words;return true;
    }
    template<class Visit> bool visit(U target,size_t first,size_t end,Visit test) const {
        if(first>=end)return false;
        std::array<const uint64_t*,screens.size()> rows;unsigned used=0;
        bool any=[&]<size_t...J>(std::index_sequence<J...>){return (select<J>(target,rows,used)&&...);}(std::make_index_sequence<screens.size()>{});
        if(!any)return false;
        const size_t fw=first/64,lw=(end-1)/64;
        auto emit=[&](size_t w,uint64_t bits){
            if(w==fw)bits &= ~UINT64_C(0)<<(first%64);
            if(w==lw && end%64)bits &= (UINT64_C(1)<<(end%64))-1;
            while(bits){unsigned bit=std::countr_zero(bits);bits&=bits-1;if(test(w*64+bit))return true;}
            return false;
        };
#ifdef __AVX512F__
        for(size_t w=fw/8*8;w<=lw;w+=8){
            __m512i v=_mm512_set1_epi64(-1);
            for(unsigned j=0;j<used;j++)v=_mm512_and_si512(v,_mm512_loadu_si512(rows[j]+w));
            unsigned live=_mm512_test_epi64_mask(v,v);
            if(!live)continue;
            if(w<fw)live&=255u<<(fw-w);
            if(lw-w<7)live&=(1u<<(lw-w+1))-1;
            alignas(64) uint64_t lanes[8];_mm512_store_si512(lanes,v);
            while(live){unsigned l=std::countr_zero(live);live&=live-1;if(emit(w+l,lanes[l]))return true;}
        }
#else
        for(size_t w=fw;w<=lw;w++){
            uint64_t bits=~UINT64_C(0);
            for(unsigned j=0;j<used && bits;j++)bits&=rows[j][w];
            if(emit(w,bits))return true;
        }
#endif
        return false;
    }
};

// A blocked Bloom filter is solely a rejection cache. Every possible hit
// is recovered from exact 128-bit sixth powers before it can be reported.
struct PairTable {
    std::vector<U> powers;
    std::vector<uint64_t> bloom;
    MaskIndex single,pair;
#ifndef UNFILTERED_FOUR
    MaskIndex triple;
#endif
    static uint64_t hash(U t) {
        uint64_t h=uint64_t(t)+uint64_t(t>>64)*0x9e3779b97f4a7c15ULL;
        h=(h^(h>>30))*0xbf58476d1ce4e5b9ULL;h=(h^(h>>27))*0x94d049bb133111ebULL;return h^(h>>31);
    }
    static uint64_t fingerprint(uint64_t h){return (1ULL<<(h%64))|(1ULL<<((h>>6)%64))|(1ULL<<((h>>12)%64))|(1ULL<<((h>>18)%64));}
    explicit PairTable(unsigned n,unsigned bloomMiB=maxBloomMiB):powers(n){
        if(!std::has_single_bit(bloomMiB) || bloomMiB>maxBloomMiB)throw std::invalid_argument("Bloom MiB must be a power of two from 1 to 2048");
        for(unsigned i=0;i<n;i++)powers[i]=sixth(i+1);
        single.build(powers,1);pair.build(powers,2);
#ifndef UNFILTERED_FOUR
        triple.build(powers,3);
#endif
        uint64_t count=uint64_t(n)*(n+1)/2;
        uint64_t maxWords=(uint64_t(bloomMiB)<<20)/sizeof(uint64_t);
        bloom.resize(std::min(maxWords,std::bit_ceil(std::max<uint64_t>(1,(count+7)/8))));
        // Stage the exact same Bloom updates. Prefetching random cache lines allows
        // multiple independent memory requests to run during table construction.
        struct Update { uint64_t* word; uint64_t bits; };
        constexpr size_t lookahead = 64;
        std::array<Update,lookahead> pending;
        for(size_t y=0;y<powers.size();++y) {
            const U high=powers[y];
            for(size_t x=0;x<=y;++x) {
                uint64_t h=hash(high+powers[x]);
                uint64_t* word=&bloom[(h>>24)&(bloom.size()-1)];
                __builtin_prefetch(word,1,1);
                auto& slot=pending[x%lookahead];
                if(x>=lookahead)*slot.word|=slot.bits;
                slot={word,fingerprint(h)};
            }
            size_t firstPending=y+1>lookahead?y+1-lookahead:0;
            for(size_t x=firstPending;x<=y;++x) {
                const auto& slot=pending[x%lookahead];
                *slot.word|=slot.bits;
            }
        }
    }
    size_t cutoff(U s,unsigned count) const{return std::upper_bound(powers.begin(),powers.end(),s/count)-powers.begin();}
    bool solvePair(U s,size_t first,std::vector<unsigned>& out) const{
        uint64_t h=hash(s),bits=fingerprint(h);
        if((bloom[(h>>24)&(bloom.size()-1)]&bits)!=bits)return false;
        return single.visit(s,first,cutoff(s,2),[&](size_t i){
            U need=s-powers[i];auto j=std::lower_bound(powers.begin()+i,powers.end(),need);
            if(j==powers.end()||*j!=need)return false;
            out.push_back(i+1);out.push_back(j-powers.begin()+1);return true;});
    }
    bool solveThree(U s,size_t first,std::vector<unsigned>& out) const{
        return pair.visit(s,first,cutoff(s,3),[&](size_t i){
            if(!solvePair(s-powers[i],i,out))return false;
            out.push_back(i+1);return true;});
    }
    Result represent(unsigned count,U s) const{
        std::vector<unsigned> out;
        if(count==2){if(solvePair(s,0,out))return out;}
        else if(count==3){if(solveThree(s,0,out))return out;}
        else if(count==4){
            size_t end=cutoff(s,4);
            auto tryFirst=[&](size_t i) {
                if(!solveThree(s-powers[i],i,out))return false;
                out.push_back(i+1);
                return true;
            };
#ifdef UNFILTERED_FOUR
            for(size_t i=0;i<end;i++)if(tryFirst(i))return out;
#else
            if(triple.visit(s,0,end,tryFirst))return out;
#endif
        }else throw std::runtime_error("bad count");
        return {};
    }
};

static unsigned inverse(unsigned a,unsigned m){
    int64_t t=0,u=1,x=m,y=a;
    while(y){int64_t q=x/y;int64_t r=x-q*y;x=y;y=r;r=t-q*u;t=u;u=r;}
    if(x!=1)throw std::runtime_error("noncoprime CRT moduli");
    return (t%m+m)%m;
}
struct Candidate {unsigned x; Outer power;};
struct Solver {
    const PairTable& pairs;
    std::vector<Outer> powers;
    std::array<std::vector<std::vector<unsigned>>,3> roots;
    static constexpr uint64_t unit=radix;
    std::array<std::array<unsigned,3>,8> inv{};
    // A mask-1 candidate is x=0 modulo 21 and x^6 equals the target
    // modulo 64. For a fixed unit residue, every smaller target uses a
    // prefix of the same ascending list. Cache its modular subtraction table.
    std::array<MaskIndex,64> evenException;
    explicit Solver(const PairTable& p,unsigned limit):pairs(p),powers(limit+1){
        for(unsigned x=1;x<=limit;x++)powers[x]=Outer::power(x);
        std::array<std::vector<U>,64> quotients;
        for (unsigned x=21;x<=limit;x+=42) {
            quotients[powers[x].residue%64].push_back(powers[x].quotient);
        }
        for (unsigned r=0;r<64;r++) if(!quotients[r].empty()) {
            evenException[r].build(quotients[r],2);
        }
        for(unsigned j=0;j<3;j++){
            roots[j].resize(mods[j]);
            for(unsigned x=1;x<mods[j];x++)if(x%primes[j])roots[j][sixth(x)%mods[j]].push_back(x);
        }
        for(unsigned mask=1;mask<=7;mask++){
            uint64_t step=1;
            for(unsigned j=0;j<3;j++){unsigned m=mask&(1<<j)?mods[j]:primes[j];inv[mask][j]=inverse(step%m,m);step*=m;}
        }
    }
    std::vector<Candidate> candidates(Outer target,unsigned limit,unsigned mask) const{
        std::vector<uint64_t> residues{0};uint64_t step=1;
        const std::vector<unsigned> zero{0};
        for(unsigned j=0;j<3;j++){
            bool active=mask&(1<<j);unsigned m=active?mods[j]:primes[j];
            auto& rr=active?roots[j][target.residue%mods[j]]:zero;
            std::vector<uint64_t> next;
            for(auto r:residues)for(auto s:rr){uint64_t delta=(s+m-r%m)%m;next.push_back(r+step*(delta*inv[mask][j]%m));}
            step*=m;residues.swap(next);
        }
        std::vector<Candidate> out;
        for(auto r:residues)for(uint64_t x=r?r:step;x<=limit && powers[x]<target;x+=step)out.push_back({unsigned(x),powers[x]});
        std::sort(out.begin(),out.end(),[](auto& x,auto& y){return x.x<y.x;});return out;
    }
    std::optional<Tuple> primitive(Outer target,unsigned limit,Stats& stats,int onlyPartition=-1) const{
        std::array<std::vector<Candidate>,8> choices;
        for(unsigned mask=1;mask<=7;mask++)choices[mask]=candidates(target,limit,mask);
        for(int b=0;b<5;b++){
            if(onlyPartition!=-1 && onlyPartition!=b)continue;
            std::vector<unsigned> masks;
            for(auto m:partitions[b])if(m)masks.push_back(m);
            std::sort(masks.begin(),masks.end(),[&](auto i,auto j){return choices[i].size()<choices[j].size();});
            if(choices[masks[0]].empty())continue;
            auto& large=choices[masks.back()];unsigned count=5-masks.size();
            MaskIndex filtered;std::vector<U> quotients;
            const MaskIndex* lastFilter=nullptr;
            if(count==2){
                if(masks.back()==1)lastFilter=&evenException[target.residue%64];
                else {
                    for(const auto& c:large)quotients.push_back(c.power.quotient);
                    filtered.build(quotients,2);
                    lastFilter=&filtered;
                }
            }
            Tuple term{};
            auto walk=[&](auto&& self,unsigned i,Outer left)->bool{
                if(i+1<masks.size()){
                    for(auto& c:choices[masks[i]]){if(c.power>=left)break;term[i]=c.x;if(self(self,i+1,left-c.power))return true;}
                    return false;
                }
                size_t end=std::lower_bound(large.begin(),large.end(),left,[](const Candidate& c,Outer s){return c.power<s;})-large.begin();
                stats.assignments[b]+=end;
                if(!end)return false;
                U whole=left.quotient;
                if(left.residue!=large[0].power.residue)throw std::runtime_error("CRT divisibility invariant");
                auto test=[&](size_t k){
                    U norm=whole-large[k].power.quotient;
                    auto rem=pairs.represent(count,norm);if(!rem)return false;
                    term[i]=large[k].x;for(size_t j=0;j<rem->size();j++)term[i+1+j]=42*(*rem)[j];return true;
                };
                if(count==2)return lastFilter->visit(whole,0,end,test);
                for(size_t k=0;k<end;k++)if(test(k))return true;
                return false;
            };
            if(walk(walk,0,target)){
                std::sort(term.begin(),term.end());Outer sum;for(auto x:term)sum+=Outer::power(x);
                if(!term[0]||sum!=target)throw std::runtime_error("invalid solution");
                return term;
            }
        }
        return {};
    }
    std::optional<Tuple> solve(unsigned f, Stats& stats) const {
        unsigned reduced=f, factor=1;
        for(unsigned p:primes) while(reduced%p==0){reduced/=p;factor*=p;}
        auto result=primitive(powers[reduced],reduced-1,stats);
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
    PairTable wide(145);
    Solver crt(wide,130000);
    // Exercise partially filled words, upper/lower cutoffs, repetitions,
    // and sums whose bases straddle both 64-candidate boundaries.
    for (unsigned count=2;count<=4;count++) {
        for (unsigned a : {1U,63U,64U,65U,127U,128U,129U,144U}) {
            U value=0;
            for (unsigned k=0;k<count;k++) value+=sixth(std::min(145U,a+k));
            auto representation=wide.represent(count,value);
            if (!representation || representation->size()!=count) throw std::runtime_error("word boundary test");
            U sum=0;
            for (auto x:*representation) sum+=sixth(x);
            if (sum!=value) throw std::runtime_error("word boundary exact sum");
        }
    }
    // Compare every CRT candidate against direct full-modulus substitution.
    // The limits exceed 7^6 and exercise multiple CRT progressions.
    for (unsigned f : {1009U,42013U,129649U}) {
        U target=sixth(f);
        for (unsigned mask=1;mask<=7;mask++) {
            auto found=crt.candidates(target,f-1,mask);
            size_t pos=0;
            for (unsigned x=1;x<f;x++) {
                bool valid=true;
                for (unsigned j=0;j<3;j++) {
                    if (mask&(1<<j)) valid &= (x%primes[j]!=0 && sixth(x)%mods[j]==target%mods[j]);
                    else valid &= (x%primes[j]==0);
                }
                if (valid && (pos>=found.size() || found[pos++].x!=x)) throw std::runtime_error("missing CRT candidate");
            }
            if (pos!=found.size()) throw std::runtime_error("excess CRT candidate");
        }
    }
    // Each normalized common remainder below uses bases beyond the first
    // 64-bit mask word. Pin the exceptional partition to test all five.
    for (int b=0;b<5;b++) {
        U value=0;
        unsigned i=0;
        for (;i<3 && partitions[b][i];i++) {
            unsigned x=42;
            for(unsigned j=0;j<3;j++)if(partitions[b][i]&(1<<j))x/=primes[j];
            value+=sixth(x*(101+6*i));
        }
        for(unsigned j=i;j<5;j++)value+=sixth(42*(126+j-i));
        Stats stats;
        if(!crt.primitive(value,42*131,stats,b))throw std::runtime_error("high planted partition");
    }
    std::cout<<"Self-tests passed: exact 2/3/4-term sums including word boundaries; ten planted positive targets covering all five partitions; direct CRT enumeration at three bounds; brute force for f=1..45.\n";
}
int main(int argc,char**argv){
    if(argc==2 && std::string(argv[1])=="--self-test"){selfTest();return 0;}
    if(argc!=3 && argc!=5) { std::cerr<<"usage: search first last [--bloom-mib N] (inclusive), or search --self-test\n";return 2;}
    auto readBound=[](std::string_view text,unsigned& n) {
        const char* end=text.data()+text.size();
        auto result=std::from_chars(text.data(),end,n);
        return result.ec==std::errc() && result.ptr==end;
    };
    unsigned first=0,last=0;
    if(!readBound(argv[1],first)||!readBound(argv[2],last))return 2;
    unsigned bloomMiB=maxBloomMiB;
    if(argc==5 && (std::string_view(argv[3])!="--bloom-mib" || !readBound(argv[4],bloomMiB) || !std::has_single_bit(bloomMiB) || bloomMiB>maxBloomMiB))return 2;
    // Ensures the limits proved for exact outer and normalized arithmetic.
    if(first<1 || first>last || last>maxBase) return 2;
    auto start=std::chrono::steady_clock::now();
    PairTable table((last-1)/42,bloomMiB);Solver solver(table,last);
    std::cout<<"first="<<first<<" last="<<last<<" bloom_bytes="<<table.bloom.size()*8<<"\n"<<std::flush;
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
    return 0;
}
