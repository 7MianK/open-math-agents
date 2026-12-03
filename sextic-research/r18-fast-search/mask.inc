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
