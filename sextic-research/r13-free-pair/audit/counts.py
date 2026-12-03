"""Compare each mask's two counts after normalizing the order of the base labels."""
from pathlib import Path
import sys

root = Path(__file__).resolve().parent
names = (
    ('counts-20k.txt', 'counts-full20.txt'),
    ('counts-65k.txt', 'counts-shell65.txt'),
    ('counts-all3k.txt', 'counts-all3k.txt'),
)
if len(sys.argv) not in (1, 4):
    raise SystemExit('Optional arguments: inner-full outer-full all-mask count files')
for i, (original, local) in enumerate(names):
    count_file = Path(sys.argv[i+1]) if len(sys.argv) == 4 else root / local
    direct = [line.split() for line in count_file.read_text().splitlines()]
    source = [line.split() for line in (root.parent / original).read_text().splitlines()]
    if original == 'counts-all3k.txt':
        masks = [f'{a}{b}{c}' for a in range(8) for b in range(a, 8)
                 for c in range(b, 8) if not ((a & b) | (a & c) | (b & c))]
    else:
        masks = ['007', '016', '025', '034', '124']
    assert len(direct) == len(source) == len(masks)
    for index, (src, ind) in enumerate(zip(source, direct, strict=True)):
        assert int(src[0]) == index and masks[index] == ind[0] and src[1:] == ind[1:]
    print(original, len(source), sum(int(x[1]) for x in direct),
          sum(int(x[2]) for x in direct), 'all mask counts agree')
