#!/usr/bin/env python3
"""Audit exact sixth-power census logs. Exit 0 if complete, 3 for a verified witness, 1 on error."""
import argparse
from hashlib import sha256
import json
from math import isfinite
from pathlib import Path
import re
import sys

INTEGER = r'(?:0|[1-9][0-9]*)'
FILENAME = re.compile(rf'run-({INTEGER})-({INTEGER})\.txt')
HEADER = re.compile(rf'first=({INTEGER}) last=({INTEGER}) (bloom_bytes|pair_sums)=({INTEGER})')
ROW = re.compile(rf'f=({INTEGER}) (NONE|FOUND) partitions ((?:{INTEGER} ){{4}}{INTEGER})(?: ((?:{INTEGER} ){{4}}{INTEGER}))?')
FOOTER = re.compile(r'complete seconds=([0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?)')


def reject(file, message):
    raise ValueError(f'{file.name}: {message}')


def complete_line(file, stream):
    line = stream.readline()
    if not line.endswith('\n'):
        reject(file, 'missing or unterminated line')
    return line[:-1]


def audit_file(file, low, high, digest, normalized_counts, last):
    local = sha256()
    totals = [0] * 5
    witness = None
    with file.open(encoding='ascii', newline=None) as stream:
        header = HEADER.fullmatch(complete_line(file, stream))
        if not header or (int(header[1]), int(header[2])) != (low, high):
            reject(file, 'header disagrees with filename')
        n = (high - 1) // 42
        pairs = n * (n + 1) // 2
        words = max(1, (pairs + 7) // 8)
        expected = 8 << (words - 1).bit_length() if header[3] == 'bloom_bytes' else pairs
        if int(header[4]) != expected:
            reject(file, 'incorrect lookup-table size for the range')
        for rhs in range(low, high + 1):
            line = complete_line(file, stream)
            row = ROW.fullmatch(line)
            if not row or int(row[1]) != rhs:
                reject(file, f'expected exactly one well-formed row for f={rhs}')
            counts = [int(n) for n in row[3].split()]
            if max(counts) >= 2**64:
                reject(file, f'partition counter exceeds its 64-bit type at f={rhs}')
            for i, count in enumerate(counts):
                totals[i] += count
            terms = row[4]
            if row[2] == 'FOUND':
                if not terms:
                    reject(file, f'missing five bases at f={rhs}')
                xs = [int(x) for x in terms.split()]
                if not (0 < xs[0] and xs == sorted(xs) and xs[-1] < rhs and sum(x**6 for x in xs) == rhs**6):
                    reject(file, f'invalid five-positive-term sixth-power witness at f={rhs}')
                witness = dict(rhs=rhs, bases=xs)
            elif terms is not None:
                reject(file, f'unexpected bases on a NONE row at f={rhs}')
            else:
                # Removing factors of 2, 3 and 7 gives the identical primitive
                # decision problem. Counts must agree for all completed NONE
                # rows sharing this core, even across independently run chunks.
                core = rhs
                for prime in (2, 3, 7):
                    while core % prime == 0:
                        core //= prime
                if 2 * core <= last:
                    original = normalized_counts.setdefault(core, counts)
                    if counts != original:
                        reject(file, f'partition counts disagree for reduced f={core} at f={rhs}')
            normalized = (line + '\n').encode('ascii')
            local.update(normalized)
            digest.update(normalized)
            if witness:
                break
        if not witness:
            footer = FOOTER.fullmatch(complete_line(file, stream))
            if not footer or not isfinite(float(footer[1])):
                reject(file, 'missing or invalid completion footer')
        # The executable returns immediately after FOUND, without a footer.
        if stream.read(1):
            reject(file, 'unexpected data following the final row or footer')
    return dict(first=low, planned_last=high, actual_last=rhs,
                partition_totals=totals, rows_sha256=local.hexdigest()), witness


def audit(directory, first, last):
    if not directory.is_dir() or not 1 <= first <= last <= 1_000_000:
        raise ValueError('expected a log directory and a range within 1..1000000')
    runs = []
    for path in directory.glob('run-*.txt'):
        name = FILENAME.fullmatch(path.name)
        if not name:
            reject(path, 'invalid run filename')
        a, b = int(name[1]), int(name[2])
        if not first <= a <= b <= last:
            reject(path, 'range falls outside requested coverage')
        runs.append((a, b, path))
    runs.sort()
    if not runs:
        raise ValueError('no run-A-B.txt logs found')
    digest, totals, records, gaps, witnesses = sha256(), [0]*5, [], [], []
    normalized_counts = {}
    previous_plan = first - 1
    next_rhs = first
    for a, b, path in runs:
        if a <= previous_plan:
            reject(path, 'overlapping planned intervals')
        if a > next_rhs:
            gaps.append([next_rhs, a - 1])
        record, witness = audit_file(path, a, b, digest, normalized_counts, last)
        records.append(record)
        for k, n in enumerate(record['partition_totals']):
            totals[k] += n
        if witness:
            witnesses.append(witness)
        next_rhs = record['actual_last'] + 1
        previous_plan = b
    if next_rhs <= last:
        gaps.append([next_rhs, last])
    if gaps and not witnesses:
        raise ValueError(f'incomplete requested coverage: {gaps}')
    count = sum(r['actual_last'] - r['first'] + 1 for r in records)
    return dict(status='verified_witness' if witnesses else 'complete', first=first, last=last,
                rows_checked=count, coverage_complete=not gaps, missing_ranges=gaps,
                partition_totals=totals, witnesses=witnesses, rows_sha256=digest.hexdigest(), runs=records)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    parser.add_argument('--first', type=int, default=1)
    parser.add_argument('--last', type=int, default=1_000_000)
    args = parser.parse_args()
    try:
        result = audit(args.directory, args.first, args.last)
    except (OSError, ValueError) as error:
        sys.exit(str(error))
    print(json.dumps(result, indent=2))
    sys.exit(3 if result['witnesses'] else 0)
