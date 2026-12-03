#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

using Wide = __uint128_t;

Wide sixth(unsigned n) {
    Wide cube = Wide(n) * n * n;
    return cube * cube;
}

struct Stats {
    std::uint64_t midpoints = 0;
    std::uint64_t surviving_midpoints = 0;
    std::uint64_t comparisons = 0;
};

struct Quartet {
    unsigned a, b, c, d;
};

std::vector<bool> allowed_sums(Wide target, unsigned m) {
    unsigned residue = target % m;
    std::vector<unsigned> powers(m);
    for (unsigned i = 0; i < m; ++i) powers[i] = sixth(i) % m;
    std::vector<bool> result(m, false);
    for (unsigned h = 0; h < m; ++h) {
        std::vector<bool> pair(m, false);
        for (unsigned i = 0; i < m; ++i)
            pair[(powers[i] + powers[(h+m-i) % m]) % m] = true;
        for (unsigned v = 0; v < m; ++v)
            if (pair[v] && pair[(residue+m-v) % m]) result[h] = true;
    }
    return result;
}

std::vector<Quartet> search(Wide target, unsigned limit, Stats &stats) {
    std::vector<std::vector<bool>> filters;
    for (unsigned m : {64, 81, 49, 13, 19, 23, 31, 37, 43, 61, 73, 109})
        filters.push_back(allowed_sums(target, m));
    std::vector<Wide> powers(limit+1);
    for (unsigned i = 0; i <= limit; ++i) powers[i] = sixth(i);
    std::vector<Quartet> hits;
    for (unsigned h = 2; h <= 2*limit; ++h) {
        ++stats.midpoints;
        bool possible = true;
        for (const auto &flags : filters)
            if (!flags[h % flags.size()]) { possible = false; break; }
        if (!possible) continue;
        ++stats.surviving_midpoints;
        unsigned i = h>limit ? h-limit : 1;
        unsigned j = h/2;
        // The pair contribution strictly decreases with the smaller base.
        while (i <= j) {
            ++stats.comparisons;
            Wide value = powers[i]+powers[h-i]+powers[j]+powers[h-j];
            if (value == target) hits.push_back({i,h-i,j,h-j});
            if (value >= target) ++i;
            if (value <= target) --j;
        }
    }
    return hits;
}

int main() {
    for (const auto q : {Quartet{1,1,1,1}, Quartet{1,4,2,3}, Quartet{21,34,27,28}}) {
        Stats control;
        Wide target = sixth(q.a)+sixth(q.b)+sixth(q.c)+sixth(q.d);
        auto hits = search(target, std::max(q.b,q.d), control);
        assert(std::any_of(hits.begin(), hits.end(), [&](Quartet w) {
            return q.a==w.a && q.b==w.b && q.c==w.c && q.d==w.d;
        }));
    }
    unsigned f, e, count=0, matches=0;
    constexpr unsigned limit = 1000000;
    Stats stats;
    while (std::cin >> f >> e) {
        assert(e>0 && e<f && f<=limit);
        for (unsigned k=1; k*f<=limit; ++k) {
            unsigned F=k*f, E=k*e;
            Wide difference=sixth(F)-sixth(E);
            assert(difference % sixth(42)==0);
            auto hits = search(difference / sixth(42), (F-1)/42, stats);
            ++count;
            for (auto q : hits) {
                std::cout<<"witness "<<42*q.a<<" "<<42*q.b<<" "<<42*q.c<<" "
                         <<42*q.d<<" "<<E<<" "<<F<<"\n";
                ++matches;
            }
        }
    }
    std::cout<<"endpoint pairs with scales "<<count<<"\nmidpoints "<<stats.midpoints
             <<"\nsurviving midpoint filters "<<stats.surviving_midpoints
             <<"\nexact comparisons "<<stats.comparisons<<"\nwitnesses "<<matches<<"\n";
}
