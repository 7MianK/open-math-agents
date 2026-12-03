#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

using u64 = std::uint64_t;
constexpr u64 prime_power = 887503681;  // 31^6

static u64 sixth_mod(u64 x, u64 m) {
    u64 square = x * x % m;
    u64 cube = square * x % m;
    return cube * cube % m;
}

static std::vector<u64> sixth_roots_of_one() {
    u64 modulus = 1;
    std::vector<u64> roots{0};
    for (unsigned exponent = 1; exponent <= 6; ++exponent) {
        std::vector<u64> lifted;
        for (u64 root : roots) {
            for (u64 j = 0; j < 31; ++j) {
                u64 candidate = root + j * modulus;
                if (sixth_mod(candidate, 31 * modulus) == 1)
                    lifted.push_back(candidate);
            }
        }
        roots = std::move(lifted);
        modulus *= 31;
    }
    assert(modulus == prime_power && roots.size() == 6);
    return roots;
}

static unsigned valuation(u64 n) {
    assert(n > 0);
    unsigned exponent = 0;
    while (n % 31 == 0) {
        n /= 31;
        ++exponent;
    }
    return exponent;
}

// The four factors stay within 64 bits throughout the declared domain.
static unsigned delta_valuation(u64 f, u64 e) {
    return valuation(f - e) + valuation(f + e)
        + valuation(f*f + f*e + e*e) + valuation(f*f - f*e + e*e);
}

struct Counts {
    u64 divisible = 0;
    u64 at_least_six = 0;
    u64 positive_multiple_of_six = 0;
    u64 excluded = 0;
};

static std::vector<int> mobius(unsigned bound) {
    std::vector<int> mu(bound + 1);
    std::vector<bool> composite(bound + 1);
    std::vector<unsigned> primes;
    mu[1] = 1;
    for (unsigned k = 2; k <= bound; ++k) {
        if (!composite[k]) {
            primes.push_back(k);
            mu[k] = -1;
        }
        for (unsigned p : primes) {
            if (p > bound / k) break;
            composite[k*p] = true;
            if (k % p == 0) break;  // mu[k*p] is zero
            mu[k*p] = -mu[k];
        }
    }
    return mu;
}

static Counts census(unsigned bound) {
    std::array<std::array<unsigned, 31>, 31> prefix{};
    for (unsigned r = 1; r < 31; ++r) {
        prefix[r] = prefix[r-1];
        ++prefix[r][sixth_mod(r, 31)];
    }
    auto mu = mobius(bound);
    std::int64_t primitive = 0;
    // At each divisor, count unordered pairs in the same nonzero sixth-power
    // class, then remove common factors by Möbius inversion.
    for (unsigned d = 1; d <= bound; ++d) {
        if (!mu[d] || d % 31 == 0) continue;
        u64 limit = bound / d;
        u64 pairs = 0;
        for (unsigned residue : {1, 2, 4, 8, 16}) {
            u64 count = 6*(limit / 31) + prefix[limit % 31][residue];
            pairs += count * (count - 1) / 2;
        }
        primitive += mu[d] * static_cast<std::int64_t>(pairs);
    }
    Counts out;
    out.divisible = primitive;
    auto roots = sixth_roots_of_one();
    for (u64 e = 1; e < bound; ++e) {
        if (e % 31 == 0) continue;
        for (u64 root : roots) {
            // bound < 31^6, so the class contains at most one eligible F.
            u64 f = root * e % prime_power;
            if (f <= e || f > bound || std::gcd(f, e) != 1) continue;
            unsigned v = delta_valuation(f, e);
            assert(v >= 6);
            ++out.at_least_six;
            if (v % 6 == 0) ++out.positive_multiple_of_six;
        }
    }
    out.excluded = out.divisible - out.positive_multiple_of_six;
    return out;
}

static void self_test() {
    for (unsigned bound : {20, 100, 1000, 2400}) {
        Counts exact, fast = census(bound);
        for (unsigned f = 2; f <= bound; ++f) {
            for (unsigned e = 1; e < f; ++e) {
                if (std::gcd(f, e) != 1) continue;
                unsigned v = delta_valuation(f, e);
                exact.divisible += v > 0;
                exact.at_least_six += v >= 6;
                exact.positive_multiple_of_six += v >= 6 && v % 6 == 0;
                exact.excluded += v % 6 != 0;
            }
        }
        assert(fast.divisible == exact.divisible && fast.excluded == exact.excluded);
        assert(fast.at_least_six == exact.at_least_six);
        assert(fast.positive_multiple_of_six == exact.positive_multiple_of_six);
    }
}

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    if (std::string(argv[1]) == "--self-test") {
        self_test();
        return 0;
    }
    u64 limit = std::stoull(argv[1]);
    if (!limit || limit > 5000000) return 2;
    Counts c = census(static_cast<unsigned>(limit));
    std::cout << "maximum_F=" << limit << " divisible_31=" << c.divisible
              << " valuation_at_least_6=" << c.at_least_six
              << " valuation_positive_multiple_of_6=" << c.positive_multiple_of_six
              << " ratios_excluded_all_denominators=" << c.excluded << '\n';
}
