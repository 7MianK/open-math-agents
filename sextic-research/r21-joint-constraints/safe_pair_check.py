"""Safe necessary-condition adapter around the unchanged r20 matrix.

Accept positive rational coefficients, strip ALL rational sixth powers first.
Passing is never a proof of a rational sixth-power representation.
"""
from fractions import Fraction
from functools import cache
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations_with_replacement
from pathlib import Path
import json
import sys
from sympy import factorint

HERE = Path(__file__).resolve().parent
spec = spec_from_file_location('original_gaussian_check', HERE.parent/'r20-gaussian-matrix'/'check.py')
ORIGINAL = module_from_spec(spec)
spec.loader.exec_module(ORIGINAL)


def canonical_factors(value):
    n = Fraction(value)
    if n <= 0: raise ValueError('coefficient must be positive')
    raw = {int(p):int(e) for p,e in factorint(n.numerator).items()}
    for p,e in factorint(n.denominator).items(): raw[int(p)] = raw.get(int(p),0)-int(e)
    return {p:e%6 for p,e in sorted(raw.items()) if e%6}


@cache
def conditions(items):
    fac = dict(items)
    if fac.get(2,0) not in (0,1):
        return {'possible':False, 'reason':'2-adic exponent is neither 0 nor 1'}
    if any(p%4 == 3 for p in fac):
        return {'possible':False, 'reason':'odd inert prime in sixth-power-free coefficient'}
    if 2 not in fac and sum(e for p,e in items if p%12 == 5)%2 and all(
            pow(3,(p-1)//4,p) == pow(-1,(p-1)//12,p) for p,e in items if p%12 == 1 and e%2):
        return {'possible':False, 'reason':'quadratic reciprocity obstruction'}
    rows = ORIGINAL.matrix(fac)
    signs = ORIGINAL.test(fac)
    return {'possible':bool(signs), 'reason':'necessary tests only',
            'matrix':rows, 'sign_solutions':len(signs)}


def check(value):
    fac = canonical_factors(value)
    return dict(coefficient=str(value), canonical_factors=fac, **conditions(tuple(fac.items())))


def main():
    # Explicit regression: the old raw-CLI path rejects a true scaled pair.
    bad_raw = 65*61**6
    assert bad_raw == 61**6+122**6
    old_rows = ORIGINAL.matrix(dict(factorint(bad_raw)))
    assert old_rows == [[1,1,0],[1,0,0]]
    assert not ORIGINAL.test(dict(factorint(bad_raw)))
    assert check(bad_raw)['possible']
    assert check(4160)['possible']  # Old raw path raises on the exponent at 2.
    controls = 0
    for a,b in combinations_with_replacement(range(1,13),2):
        value = a**6+b**6
        for scale in (Fraction(1),Fraction(2),Fraction(61),Fraction(2,3)):
            assert canonical_factors(value*scale**6) == canonical_factors(value)
            assert check(value*scale**6)['possible'], (a,b,scale)
            controls += 1
    # Both split and inert primes in arbitrary common denominators disappear.
    assert check(Fraction(65, (7*61)**6))['possible']
    assert not check(Fraction(65, 7**5))['possible']
    for invalid in (0, -1):
        try:
            check(invalid)
        except ValueError:
            pass
        else:
            raise AssertionError('nonpositive input must be rejected as invalid')
    assert not check(4902915590256161)['possible']
    assert check(117650)['possible'] and check(48817442)['possible']
    result = dict(raw_input_bug=bad_raw, raw_matrix=old_rows,
                  normalized_regression=check(bad_raw),
                  positive_scaled_pair_controls=controls,
                  new_palette_checks=[check(117650),check(48817442)],
                  warning='Passing necessary conditions does not imply solubility.')
    HERE.joinpath('safe-pair-result.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(result,indent=2))
    for arg in sys.argv[1:]: print(json.dumps(check(Fraction(arg))))


if __name__ == '__main__':
    main()
