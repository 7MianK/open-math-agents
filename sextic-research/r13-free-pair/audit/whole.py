"""Recheck every descent record in both full-mask ranges and all 15 all-mask shells."""
from itertools import zip_longest
from pathlib import Path
import sys
import front, middle, last

ROOT = Path(__file__).resolve().parent.parent


def lines(paths):
    for p in paths:
        with p.open() as handle:
            yield from handle


if __name__ == '__main__':
    labels = [f'A{x}' for x in range(200, 3001, 200)]
    assert all(a == b for a, b in zip_longest(
        lines([ROOT / 'targets-all3k.txt']), lines(ROOT / f'targets-{s}.txt' for s in labels)))
    for s in ['20k', '65k', *labels]:
        print('Checking', s, flush=True)
        front.run(s)
        middle.run(s)
        if s != '20k':
            last.run(s)
    print('Both complete censuses verified.')
