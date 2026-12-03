#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>

using i64 = long long;
using i128 = __int128_t;
using Point = std::array<i64, 3>;

bool exact_cube(i128 n, i64 &root) {
    const bool negative = n < 0;
    if (negative) n = -n;
    i64 k = std::llround(std::cbrt(static_cast<long double>(n)));
    while (i128(k) * k * k < n) ++k;
    while (i128(k) * k * k > n) --k;
    root = negative ? -k : k;
    return i128(k) * k * k == n;
}

int main(int argc, char **argv) {
    if (argc != 2) return 2;
    const int h = std::atoi(argv[1]);
    if (h < 1 || h > 150) return 2;
    std::vector<Point> points;
    Point input;
    while (std::cin >> input[0] >> input[1] >> input[2]) {
        // Guarantees that the dot product and its doubling stay in int64_t.
        for (auto x : input) if (std::llabs(x) > 9000000000000000000LL/(6*h)) return 2;
        points.push_back(input);
    }
    const int maxq = 3*h*h;
    std::vector<int> cube_root(maxq+1), smallest_gcd(maxq+1,1);
    for (int k=1; k*k*k<=maxq; ++k) {
        const int cube=k*k*k;
        cube_root[cube]=k;
        for (int q=cube; q<=maxq; q+=cube) smallest_gcd[q]=cube;
    }
    for (int q=1; q<=maxq; ++q) smallest_gcd[q]=q/smallest_gcd[q];
    i64 directions=0,cube_denoms=0,proper_denoms=0,hits=0;
    int max_root_denom=0;
    for (int x=0;x<=h;++x) for (int y=-h;y<=h;++y) for (int z=-h;z<=h;++z) {
        if (x==0 && (y<0 || (y==0 && z<=0))) continue;
        if (std::gcd(x,std::gcd(y,z))!=1) continue;
        const int q=x*x+y*y+z*z;
        const Point v={x,y,z};
        ++directions;
        for (std::size_t i=0;i<points.size();++i) {
            const auto &p=points[i];
            const i64 dot2=2*(x*p[0]+y*p[1]+z*p[2]);
            if (dot2%smallest_gcd[q]) continue;
            const i64 common=std::gcd(dot2,i64(q));
            const int denom=int(q/common), d=cube_root[denom];
            if (!d) continue;
            ++cube_denoms;
            proper_denoms+=d>1;
            max_root_denom=std::max(max_root_denom,d);
            Point roots;
            bool all=true;
            for (int j=0;j<3 && all;++j) {
                const i128 num=i128(p[j])*denom-i128(dot2/common)*v[j];
                all=exact_cube(num,roots[j]) && roots[j]!=0;
            }
            if (all) {
                ++hits;
                std::cout<<"H "<<i<<" "<<x<<" "<<y<<" "<<z<<" "<<d<<" "
                         <<roots[0]<<" "<<roots[1]<<" "<<roots[2]<<"\n";
            }
        }
    }
    std::cout<<"S "<<points.size()<<" "<<h<<" "<<directions<<" "
             <<directions*points.size()<<" "<<cube_denoms<<" "<<proper_denoms<<" "
             <<max_root_denom<<" "<<hits<<"\n";
}
