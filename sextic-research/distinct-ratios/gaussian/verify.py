"""Verify Gaussian obstructions to the two residual pairs, using only Python's standard library."""

import json
from functools import cache
from math import gcd, prod
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def main():
    folder = Path(__file__).resolve().parent
    certificates = json.loads((folder / "certificates.json").read_text())
    primes = certificates["primality"]

    @cache
    def check_prime(n):
        if n == 2:
            return
        require(n > 2, f"invalid candidate prime {n}")
        data = primes[str(n)]
        factors = data["factors"]
        g = data["generator"]
        require(len({q for q, e in factors}) == len(factors), "repeated factor")
        require(all(2 <= q < n and e >= 1 for q, e in factors), "invalid factor")
        require(prod(q**e for q, e in factors) == n - 1, "incomplete factorization")
        require(pow(g, n - 1, n) == 1, "Fermat check failed")
        for q, _ in factors:
            check_prime(q)
            require(gcd(pow(g, (n - 1) // q, n) - 1, n) == 1, "order check failed")
        # For each prime divisor l of n, g has order n-1 modulo l. Thus l >= n.

    # Confirm that these certificates cover exactly the rows left by the preceding sieve.
    survivors = json.loads((folder.parent / "ramified-result.json").read_text())
    targets = {(int(r), b, c) for r, rows in survivors.items() for b, c in rows}
    rows = certificates["rows"]
    require(len(rows) == len(targets), "unexpected row count")
    require({(row["r"], row["B"], row["C"]) for row in rows} == targets, "row mismatch")

    for row in rows:
        r, b, c, p, i, a = (row[k] for k in ("r", "B", "C", "p", "i", "a"))
        check_prime(p)
        require(b in (1, 2) and r == b * c, "these rows require a primitive coefficient 1 or 2")
        require(c % p == 0 and p % 12 == 1, "invalid ramified prime")
        require((i * i + 1) % p == 0, "invalid square root of -1")
        inv_a = pow(a, -1, p)
        roots = sorted({a % p, (-a) % p, inv_a, (-inv_a) % p})
        require(len(roots) == 4 and all((s**4 - s**2 + 1) % p == 0 for s in roots),
                "quartic roots failed")
        # A degree-four polynomial over a field has at most four roots.
        twist = i if b == 2 else 1
        values = []
        for s in roots:
            h = (s + i) * pow((s - i) * twist, -1, p) % p
            require(h != 0, "nonunit character argument")
            values.append(pow(h, (p - 1) // 6, p))
        require(all(v != 1 for v in values), "possible sixth power")
        cube_test = pow(3, (p - 1) // 3, p)
        require(cube_test != 1, "3 may be a cube")
        print(f"r={r}  p={p}  cubic test for 3={cube_test}")
        print(f"  quartic roots={roots}  sixth-power tests={values}")
    print(f"Verified {len(rows)} exclusions and {check_prime.cache_info().currsize} prime certificates/base cases.")


if __name__ == "__main__":
    main()
