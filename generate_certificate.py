"""Locate the four transitions of the full-coefficient Cartesian interval test."""

import json
import runpy
from itertools import product
from pathlib import Path

from mpmath import iv, mp

if not __debug__:
    raise SystemExit('Run without -O or -OO.')

helper = runpy.run_path(str(Path(__file__).resolve().with_name('verify_tightness.py')))
BOUNDS = helper['BOUNDS']
CHANNELS = helper['CHANNELS']
SCALE = helper['SCALE']
UNIT = helper['UNIT']
inverse_factor = helper['inverse_factor']


def transition(real_side, imag_side):
    diagonal0, diagonal1, constant, slope = (iv.mpf(side) / 100 for side in BOUNDS)

    def endpoints(real, imag):
        position = iv.mpc(real, imag)
        factor0, factor1 = (1 / inverse_factor(position, *channel)[0] for channel in CHANNELS)
        coupling = constant + slope * (position * position / SCALE - 1)
        value = ((1 - diagonal0 * factor0) * (1 + diagonal1 * factor1) +
                 coupling * coupling * factor0 * factor1)
        return mp.mpf(getattr(value.real, real_side)), mp.mpf(getattr(value.imag, imag_side))

    real, imag = mp.findroot(endpoints, (mp.mpf('7.144'), mp.mpf('-0.057')))
    return real * UNIT, imag * UNIT


def main():
    with mp.workdps(30):
        points = [transition(*sides) for sides in product('ab', repeat=2)]
        real, imag = zip(*points)
        box = [int(mp.floor(min(real))), int(mp.ceil(max(real))) + 1,
               100 * int(mp.floor(min(imag) / 100)), 100 * int(mp.ceil(max(imag) / 100))]
    folder = Path(__file__).resolve().parent / 'submission'
    folder.mkdir(exist_ok=True)
    (folder / 'pole_box.json').write_text(json.dumps({'box': box}) + '\n', encoding='ascii')
    print('Wrote box:', box)


if __name__ == '__main__':
    main()
