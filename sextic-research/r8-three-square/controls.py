#!/usr/bin/env python3
"""Recover planted nonintegral solutions with the search and sieve used on targets."""
from fractions import Fraction
from math import gcd
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import json
from rotations import certify
from circles import gaussian, powers

HERE = Path(__file__).resolve().parent

def cube_mod_5_power(u, exponent):
    mod = 5**exponent
    assert gcd(u, mod) == 1
    return pow(u, pow(3, -1, 4*5**(exponent - 1)), mod)

def chord_control(exe):
    # Reflection in the primitive direction (11, 2, 0) has denominator 125.
    b = cube_mod_5_power(-117 * pow(44, -1, 5**6), 6)
    num = -117 - 44*b**3, -44 + 117*b**3
    assert all(v % 5**6 == 0 for v in num)
    p = [v//5**6 for v in num]+[27]
    found = run([exe,'11'],input=' '.join(map(str,p))+'\n',
                text=True,check=True,capture_output=True).stdout.splitlines()
    expected = f'H 0 11 2 0 5 1 {b} 15'
    assert expected in found
    x,y,z = Fraction(1,5),Fraction(b,5),3
    assert sum(v*v for v in p) == x**6+y**6+z**6
    return dict(direction=[11,2,0], sphere_point=p, reduced_denominator=5,
                roots=[str(x),str(y),str(z)], recovered=expected)

def long_control():
    # Inverting a prescribed 36th rotation constructs an integral seed exactly.
    k = 12
    a,c = powers((2,1),6*k)
    mod = 5**(6*k)
    b = cube_mod_5_power(-a*pow(c,-1,mod),6*k)
    u,v = gaussian((a,-c),(1,b**3))
    assert u%mod == 0 and v%mod == 0
    p = (27,u//mod,v//mod)
    power = 3*k
    rotated = tuple(Fraction(n,5**power) for n in gaussian((a,c),p[1:]))
    d = 5**k
    assert rotated == (Fraction(1,d)**3,Fraction(b,d)**3)
    assert sum(x*x for x in p) == 3**6+Fraction(1,d)**6+Fraction(b,d)**6
    out = certify(p,(2,1,0,0))
    assert power in out['bounded_survivors']
    return dict(quaternion=[2,1,0,0], exponent=power, sphere_point=p, reduced_denominator=d,
                roots=['3',str(Fraction(1,d)),str(Fraction(b,d))],
                sieve_surviving_exponents=sorted(out['bounded_survivors']))

if __name__ == '__main__':
    with TemporaryDirectory() as td:
        exe=Path(td)/'chords'
        run(['g++','-O3','-std=c++17',str(HERE/'chords.cpp'),'-o',str(exe)],check=True)
        a=chord_control(exe)
    b=long_control()
    payload={'reversible_chord':a,'quaternion_orbit':b}
    (HERE/'controls.json').write_text(json.dumps(payload,indent=2)+'\n')
    print('Recovered chord denominator',a['reduced_denominator'],'and rotation denominator',
          b['reduced_denominator'],'at exponent',b['exponent'])
