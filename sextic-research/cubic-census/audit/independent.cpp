// Enumerate cubic differences by their gap and recover the two other bases
// from divisors of their sum of cubes. No table of pairs of summands is used.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <vector>

using Z = std::int64_t;
constexpr Z q = 117649; // 7^6
Z cube(Z n) { return n*n*n; }
Z sixth(Z n, Z m) { Z c = cube(n % m) % m; return c*c % m; }
Z isqrt(Z n) {
    Z k = std::sqrt(static_cast<long double>(n));
    while ((k+1)*(k+1) <= n) ++k;
    while (k*k > n) --k;
    return k;
}

class Audit {
    int height;
    int max_sum;
    std::vector<int> primes;
    std::vector<std::array<int,4>> rows;

    void add_small_factors(Z n, std::map<int,int> &fac) const {
        for (int p : primes) {
            if (Z(p)*p > n) break;
            while (n % p == 0) { ++fac[p]; n /= p; }
        }
        // Upon exhausting the list, any remaining composite has all factors
        // larger than max_sum and cannot divide an admissible pair sum.
        if (n > 1 && n <= max_sum) ++fac[int(n)];
    }

    bool small_prime_conditions(int f, int a, int b, int c) const {
        for (int p : {2,3,7}) {
            int n = 0, unique = 0;
            for (int base : {a,b,c}) if (base % p) { ++n; unique = base; }
            int m = int(cube(p)*cube(p));
            if (n != 1 || f%p == 0 || sixth(unique,m) != sixth(f,m)) return false;
        }
        return std::gcd(a,std::gcd(b,c)) == 1;
    }

    void inspect_pair(int f, int g) {
        int u = f-g;
        if (std::gcd(f,42) != 1) return;
        for (int p : {2,3}) {
            int m = int(cube(p)*cube(p));
            if (u%p != 0 && sixth(f,m) != sixth(u,m)) return;
        }
        Z cofactor = 3*Z(f)*u + Z(g)*g;
        Z lhs = g, rhs = cofactor;
        if (g % q == 0) lhs /= q;
        else {
            if (rhs % q != 0) throw std::runtime_error("gap condition");
            rhs /= q;
        }
        // x = b/7, y = c/7, so x^3+y^3 = (f^3-u^3)/343.
        std::map<int,int> fac{{7,3}};
        add_small_factors(lhs,fac);
        add_small_factors(rhs,fac);
        Z K = 343*lhs*rhs;
        int limit = 2*((f-1)/7);
        std::vector<int> sums{1};
        for (auto [p,e] : fac) {
            auto prefix = sums.size();
            for (size_t i=0; i<prefix; ++i) {
                Z s = sums[i];
                for (int j=0; j<e && s*p<=limit; ++j) {
                    s *= p;
                    sums.push_back(int(s));
                }
            }
        }
        for (Z s : sums) {
            // 3(x−y)^2 = 4K/s − s^2.
            Z diff = 4*(K/s) - s*s;
            if (diff < 0 || diff % 3 != 0) continue;
            Z w = isqrt(diff/3);
            if (3*w*w != diff || w>=s || (w+s)%2) continue;
            int b = int(7*((s-w)/2)), c = int(7*((s+w)/2));
            if (c>=f || !small_prime_conditions(f,u,b,c)) continue;
            if (cube(f) != cube(u)+cube(b)+cube(c)) throw std::runtime_error("identity");
            std::array<int,4> row{f,u,b,c};
            std::sort(row.begin()+1,row.end());
            rows.push_back(row);
        }
    }

public:
    explicit Audit(int bound) : height(bound), max_sum(2*bound/7) {
        std::vector<bool> composite(max_sum+1);
        for (int i=2; i<=max_sum; ++i) if (!composite[i]) {
            primes.push_back(i);
            for (Z m=Z(i)*i; m<=max_sum; m+=i) composite[m]=true;
        }
    }
    void run() {
        std::vector<int> roots;
        for (Z r=0; r<q; ++r)
            if ((3*r*r-3*r+1)%q == 0) roots.push_back(int(r));
        if (roots.size()!=2) throw std::runtime_error("wrong root count");
        for (int g=1; g<height; ++g) {
            if (g%q == 0) {
                for (int f=g+1; f<=height; ++f) inspect_pair(f,g);
            } else if (g%7 != 0) {
                for (int r : roots) {
                    int residue = int(Z(g)*r%q);
                    int f = g+1+int((residue-(g+1)%q+q)%q);
                    for (; f<=height; f+=q) inspect_pair(f,g);
                }
            }
        }
        std::sort(rows.begin(),rows.end());
        if (std::adjacent_find(rows.begin(),rows.end()) != rows.end())
            throw std::runtime_error("duplicate output");
        for (auto [f,a,b,c] : rows) std::cout << f << " " << a << " " << b << " " << c << "\n";
    }
};

int main(int argc,char **argv) {
    if (argc!=2) return 2;
    int bound=std::stoi(argv[1]);
    if (bound<1 || bound>1000000) return 2;
    Audit(bound).run();
}
