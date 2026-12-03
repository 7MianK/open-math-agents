"""Verify the remaining linked curve's finite collection of global cube classes."""
import argparse
from itertools import product
import json
from math import prod
from pathlib import Path
import subprocess

S = 2451910157011021615957946
D = 2438846590886845507798417
PRIMES = (13, 17, 29, 61, 277, 7537, 6060928669)
EXPONENTS = (1, 2, 2, 1, 1, 1, 1)
HERE = Path(__file__).resolve().parent


def residue_characters(q, generator):
    values = {pow(generator, i, q): i % 3 for i in range(q - 1)}
    assert len(values) == q - 1 and (q - 1) % 3 == 0
    return values


def local_pairs(q, root, generator):
    chars = residue_characters(q, generator)
    sixths = {pow(n, 6, q) for n in range(q)}
    pairs = set()
    for z in range(q):
        if (pow(z, 6, q) - S) * pow(D, -1, q) % q not in sixths:
            continue
        values = [(z**3 + root) % q, (z**3 - root) % q]
        choices = [[chars[v]] if v else range(3) for v in values]
        pairs.update(product(*choices))
    if D % q in sixths:
        pairs.add((0, 0))
    return pairs


def character(c, logs):
    return sum(x * y for x, y in zip(c, logs, strict=True)) % 3


def verify(rows):
    assert D == prod(p**e for p, e in zip(PRIMES, EXPONENTS))
    choices = [[(e, 0), (0, e)] for e in EXPONENTS]
    active = [sum(v, ()) + (u,) for v in product(*choices) for u in range(3)]
    assert len(active) == 384
    print("initial cube classes", len(active))
    assert [a[1] for a in rows[::2]] == [7, 19, 31, 271, 13, 61]
    for first, second in zip(rows[::2], rows[1::2], strict=True):
        kind, q, j, root, g, i, left = first
        kind2, q2, j2, root2, g2, i2, right = second
        assert (kind, q, j, j2, g, i) == (kind2, q2, 1, 2, g2, i2)
        assert (root + root2) % q == 0 and (root**2-S) % q == 0
        assert len(left) == len(right) == 15
        if kind == "good":
            allowed = local_pairs(q, root, g)
            active = [c for c in active if (character(c,left),character(c,right)) in allowed]
        else:
            assert kind == "bad" and q == PRIMES[i-1]
            chars = residue_characters(q, g)
            for j, r, logs in [(1,root,left),(2,root2,right)]:
                place = 2*i-3+j
                assert logs[place] == -1
                active = [c for c in active if c[place] or character(c,logs) == chars[2*r%q]]
        print("after both places above", q, "remaining", len(active))
    assert not active


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--gp", default="gp", help="PARI/GP executable")
    args = parser.parse_args()
    run = subprocess.run([args.gp, "-fq", "-s", "256M", "descent.gp"], cwd=HERE,
                         capture_output=True, text=True, check=True)
    if run.stderr:
        raise RuntimeError(run.stderr)
    rows = []
    for line in run.stdout.splitlines():
        if line.startswith("["):
            rows.append(json.loads(line))
        else:
            print(line)
    verify(rows)
