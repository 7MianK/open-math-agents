#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>

using Wide = __uint128_t;
using Mask = std::uint64_t;
const std::array<int, 16> primes = {13,19,31,37,43,61,67,73,79,97,103,109,127,139,151,157};

struct Filter {
    std::vector<int> residues;
    std::vector<Mask> table;
};

int main(int argc, char** argv) {
    const int bound = argc == 2 ? std::atoi(argv[1]) : 5000;
    if (bound < 1 || bound > 100000) return 2;
    std::vector<int> bases;
    std::vector<Wide> powers;
    for (int a=1; a<=bound; ++a) {
        if (std::gcd(a,42) != 1) continue;
        const Wide cube=Wide(a)*a*a;
        bases.push_back(a);
        powers.push_back(cube*cube);
    }
    const int count=bases.size();
    const int blocks=(count+63)/64;
    std::array<Filter,primes.size()> filters;
    for (std::size_t i=0; i<primes.size(); ++i) {
        const int p=primes[i];
        auto &filter=filters[i];
        std::vector<bool> thrice_square(p);
        for (int r=0; r<p; ++r) thrice_square[3*r*r%p]=true;
        for (auto power:powers) filter.residues.push_back(power%p);
        filter.table.resize(p*blocks);
        for (int s=0;s<p;++s) {
            for (int k=0;k<count;++k) {
                if (thrice_square[(s+filter.residues[k])%p])
                    filter.table[s*blocks+k/64] |= Mask(1)<<(k%64);
            }
        }
    }
    std::cout << "[\n";
    bool first=true;
    for (int i=0;i<count;++i) {
        for (int j=i;j<count;++j) {
            std::array<const Mask*,primes.size()> tables;
            for (std::size_t k=0;k<primes.size();++k) {
                const auto &filter=filters[k];
                int s=filter.residues[i]+filter.residues[j];
                if (s>=primes[k]) s-=primes[k];
                tables[k]=filter.table.data()+s*blocks;
            }
            const Wide sum=powers[i]+powers[j];
            const int gcdij=std::gcd(bases[i],bases[j]);
            for (int block=j/64;block<blocks;++block) {
                Mask candidates=(block==j/64 ? (~Mask(0)<<(j%64)) : ~Mask(0));
                for (auto row:tables) {
                    candidates &= row[block];
                    if (!candidates) break;
                }
                while (candidates) {
                    const int k=block*64+__builtin_ctzll(candidates);
                    candidates &= candidates-1;
                    if (std::gcd(gcdij,bases[k])!=1) continue;
                    const Wide q=(sum+powers[k])/3;
                    auto h=static_cast<std::uint64_t>(std::sqrt(static_cast<long double>(q)));
                    while (Wide(h)*h>q) --h;
                    while (Wide(h+1)*(h+1)<=q) ++h;
                    if (Wide(h)*h!=q) continue;
                    if (!first) std::cout << ",\n";
                    std::cout << "  ["<<bases[i]<<", "<<bases[j]<<", "<<bases[k]<<", "<<h<<"]" << std::flush;
                    first=false;
                }
            }
        }
    }
    std::cout << "\n]\n";
}
