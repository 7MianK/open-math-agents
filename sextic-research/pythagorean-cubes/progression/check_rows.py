"""Check that every remaining cube allocation forces a nonconstant progression."""

import json
from pathlib import Path


def main():
    source = Path(__file__).resolve().parents[1] / 'fibres-30000.json'
    fibres = json.loads(source.read_text())
    totals = [0, 0]
    for fibre in fibres:
        for even_index, classes in fibre['rows']:
            if even_index not in (0, 1) or len(classes) != 5:
                raise ValueError(f'Unexpected allocation {fibre}')
            if any(classes[j] != 1 for j in (1 - even_index, 2, 3)):
                raise ValueError(f'Allocation does not force cubes: {classes}')
            totals[even_index] += 1
    print(f'{len(fibres)} fibres, {sum(totals)} remaining allocations, '
          f'{totals[0]} with n a cube and {totals[1]} with m a cube.')


if __name__ == '__main__':
    main()
