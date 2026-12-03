#include <algorithm>
#include <array>
#include <cstdlib>
#include <gmpxx.h>
#include <iostream>
#include <numeric>
#include <vector>

// Separate GMP census. Fix the two largest entries, and use bit indices for the
// smallest. These sieve primes are all 5 modulo 6 and disjoint from census.cpp.
int main(int argc, char** argv) {
    const int limit=argc==2 ? std::atoi(argv[1]) : 30000;
    if (limit<1 || limit>30000) return 2;
    const int primes[]={5,11,17,23,29,41,47,53,59,71,83,89,101,107,113,131,137};
    std::vector<int> bases;
    std::vector<mpz_class> sixth;
    for (int x=1;x<=limit;++x) {
        if (x%2==0 || x%3==0 || x%7==0) continue;
        bases.push_back(x);
        mpz_class y;
        mpz_ui_pow_ui(y.get_mpz_t(),x,6);
        sixth.push_back(y);
    }
    struct Gate {
        int p;
        std::vector<int> residues;
        std::vector<mpz_class> eligible;
    };
    std::vector<Gate> gates;
    for (int p:primes) {
        Gate gate{p,{},std::vector<mpz_class>(p)};
        std::vector<bool> square(p);
        for (int h=0;h<p;++h) square[h*h%p]=true;
        for (auto &z:sixth) gate.residues.push_back(mpz_fdiv_ui(z.get_mpz_t(),p));
        for (unsigned int i=0;i<bases.size();++i)
            for (int rem=0;rem<p;++rem)
                if (square[3*(rem+gate.residues[i])%p])
                    mpz_setbit(gate.eligible[rem].get_mpz_t(),i);
        gates.push_back(std::move(gate));
    }
    std::vector<std::array<unsigned long,4>> result;
    mpz_class possible, prefix, square, root;
    // 3(a^6+b^6+c^6) is square exactly when the original equation holds:
    // a square divisible by 3 has a root divisible by 3.
    for (unsigned int b=0;b<bases.size();++b) {
        mpz_setbit(prefix.get_mpz_t(),b);
        for (unsigned int c=b;c<bases.size();++c) {
            possible=prefix;
            for (const auto& gate:gates) {
                int rem=(gate.residues[b]+gate.residues[c])%gate.p;
                mpz_and(possible.get_mpz_t(),possible.get_mpz_t(),gate.eligible[rem].get_mpz_t());
                if (possible==0) break;
            }
            const int common=std::gcd(bases[b],bases[c]);
            for (mp_bitcnt_t a=mpz_scan1(possible.get_mpz_t(),0);
                 a<=b;a=mpz_scan1(possible.get_mpz_t(),a+1)) {
                if (std::gcd(common,bases[a])!=1) continue;
                square=3*(sixth[a]+sixth[b]+sixth[c]);
                if (!mpz_perfect_square_p(square.get_mpz_t())) continue;
                mpz_sqrt(root.get_mpz_t(),square.get_mpz_t());
                root/=3;
                result.push_back({static_cast<unsigned long>(bases[a]),
                                  static_cast<unsigned long>(bases[b]),
                                  static_cast<unsigned long>(bases[c]),root.get_ui()});
            }
        }
    }
    std::sort(result.begin(),result.end());
    std::cout<<"[\n";
    for (unsigned int i=0;i<result.size();++i) {
        auto v=result[i];
        std::cout<<"  ["<<v[0]<<", "<<v[1]<<", "<<v[2]<<", "<<v[3]<<"]";
        if (i+1!=result.size()) std::cout<<",";
        std::cout<<"\n";
    }
    std::cout<<"]\n";
}
