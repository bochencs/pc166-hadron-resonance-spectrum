"""Finite obstruction proof specific to the official depth-14 half-plane test."""

import hashlib
import runpy
import sys
from fractions import Fraction
from pathlib import Path

from mpmath import iv

if not __debug__:
    raise SystemExit('Run without -O or -OO.')

helper = runpy.run_path(str(Path(__file__).resolve().with_name('verify_tightness.py')))
corner_bounds = helper['corner_bounds']
require = helper['require']

CHECKER_SHA256 = '4a03a8eb3f51ddc312a02116b7e86812310446f33fd59075a36bfd130a89a4ac'


def main():
    if len(sys.argv) != 2:
        raise SystemExit('Usage: python verify_checker_limit.py path/to/check.py')
    path = Path(sys.argv[1]).resolve()
    require(hashlib.sha256(path.read_bytes()).hexdigest() == CHECKER_SHA256, 'unexpected verifier')
    corner_bounds()
    official = runpy.run_path(str(path))
    verdict = official['verify'](Path(__file__).resolve().parent / 'submission')
    require(verdict['valid'] and verdict['objective'] == 5144, 'missing matching upper bound')
    region = official['read_json'](path.with_name('records.json'))['region']
    model = official['Amplitude'](official['read_json'](path.with_name('d200.json')), region)
    require(iv.dps == 40 and official['MAX_DEPTH'] == 14, 'unexpected arithmetic or depth')

    def blocked(left, right, bottom, top):
        segment = official['complex_box'](left, right, bottom, top)
        value = model.determinant(segment)
        require(official['half_plane'](value) is None, f'unblocked probe: {segment}')

    for bottom in range(-58840, -57506 + 1):
        blocked(7145300, 7145300, bottom, bottom)
    for top in range(-55655, -54380 + 1):
        blocked(7142210, 7142210, top, top)
    print('Necessary vertical limits: bottom <= -58841, top >= -54379.')
    critical = Fraction('-55624.47')
    for left in range(7141118, 7141936 + 1):
        blocked(left, left, -57534, -57534)
    for right in range(7145495, 7146259 + 1):
        blocked(right, right, critical, critical)
    radius = Fraction(1, 8)
    require(Fraction(58841 - 54379, 2**14) > 2 * radius, 'insufficient vertical length')
    blocked(7146260, 7146260, critical - radius, critical)
    blocked(7146260, 7146260, critical, critical + radius)
    print('Necessary horizontal limits: left <= 7141117, right >= 7146261.')
    print('Sharp width for this checker: 7146261 - 7141117 = 5144.')


if __name__ == '__main__':
    main()
