#pragma once

#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

using Mask = std::uint64_t;
struct Point { int x = -1, y = 0; };
struct Classes { Mask square = 0, nonsquare = 0; };
struct Local { int p; std::vector<int> inverse, character; std::vector<std::array<Classes, 2>> by_ratio; };

inline int residue(std::int64_t v, int p) { int r = v % p; return r < 0 ? r + p : r; }
inline int power(int x, int n, int p) {
    int y = 1;
    while (n) {
        if (n & 1) y = y*x % p;
        x = x*x % p;
        n /= 2;
    }
    return y;
}
inline Point add(Point a, Point b, const Local &l) {
    if (a.x < 0) return b;
    if (b.x < 0) return a;
    int p = l.p;
    int rise, run;
    if (a.x == b.x) {
        if ((a.y + b.y) % p == 0) return {};
        rise = 3 * a.x * a.x; run = 2 * a.y;
    } else { rise = b.y - a.y; run = b.x - a.x; }
    int slope = residue(std::int64_t(rise) * l.inverse[residue(run,p)],p);
    int x = residue(slope*slope-a.x-b.x,p);
    return {x, residue(slope*(a.x-x)-a.y,p)};
}
inline bool prime(int p) { for(int d=2; d*d<=p; ++d) if(p%d==0) return false; return p>=2; }

inline Local field(int p) {
    Local l{p, std::vector<int>(p), std::vector<int>(p), {}};
    for (int i=1;i<p;++i) {
        l.inverse[i]=power(i,p-2,p);
        l.character[i]=power(i,(p-1)/2,p) == 1 ? 1 : -1;
    }
    return l;
}

inline Point from_cubic(int x, int y, int k, const Local &l) {
    int inv=l.inverse[(x+y)%l.p];
    return {12*k*inv%l.p, residue(36LL*k*(x-y)*inv,l.p)};
}

inline std::array<int,2> to_cubic(Point z, int k, const Local &l) {
    int den=l.inverse[6*z.x%l.p];
    return {residue((36*k+z.y)*den,l.p), residue((36*k-z.y)*den,l.p)};
}
