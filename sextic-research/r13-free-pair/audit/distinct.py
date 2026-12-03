"""Independently count the distinct everywhere locally soluble sixth-power classes."""
from math import prod
from pathlib import Path
import json

root = Path(__file__).resolve().parent.parent


def classes(files):
    found = set()
    count = 0
    for file in files:
        for text in file.open():
            entry = json.loads(text)
            if entry['target'][0] < 0:
                continue
            fs = [(p, v % 6) for p, v in entry['fac'] if v % 6]
            if any(p % 4 == 3 or (p == 2 and v > 1) for p, v in fs):
                continue
            n = prod(p**v for p, v in fs)
            assert n not in (1, 2)
            found.add(n)
            count += 1
    return count, found


if __name__ == '__main__':
    count1, all_masks = classes(root.glob('descent-A*.jsonl'))
    count2, full_mask = classes(root / n for n in ('descent-20k.jsonl', 'descent-65k.jsonl'))
    print('all mask rows and distinct classes:', count1, len(all_masks))
    print('full mask rows and distinct classes:', count2, len(full_mask))
    print('common, combined distinct classes:', len(all_masks & full_mask), len(all_masks | full_mask))
