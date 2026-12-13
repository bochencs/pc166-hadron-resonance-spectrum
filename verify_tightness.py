"""Bound the pole locus using a normalized determinant and interval contractions."""

import json
from itertools import product
from pathlib import Path

from mpmath import iv

if not __debug__:
    raise SystemExit('Run without -O or -OO.')

iv.dps = 50
PION = iv.mpf(4707198451331841) / 2**56
SIGMA = iv.mpf(3450047884536713) / 2**53
KAON = iv.mpf(5621370997377337) / 2**55
NUCLEON = iv.mpf(2830878552657563) / 2**53
CHANNELS = tuple(((heavy + light) / PION, (heavy - light) / PION)
                 for heavy, light in ((SIGMA, PION), (NUCLEON, KAON)))
SCALE = CHANNELS[0][0]**2
BOUNDS = ((405, 415), (-1055, -1045), (1025, 1035), (-2950, -2850))
UNIT = 10**6


def require(condition, message):
    if not condition:
        raise ValueError(message)


def inverse_factor(position, threshold, difference):
    square = position * position
    first = threshold**2 - square
    second = square - difference**2
    radicand = first * second / (4 * square * square)
    real, imag = radicand.real, radicand.imag
    require(imag > 0, 'outside the upper-half-plane square-root chart')
    modulus = iv.sqrt(real**2 + imag**2)
    if real < 0:
        vertical = iv.sqrt((modulus - real) / 2)
        horizontal = imag / (2 * vertical)
    else:
        horizontal = iv.sqrt((modulus + real) / 2)
        vertical = imag / (2 * horizontal)
    inverse = iv.mpc(horizontal, -vertical) / modulus
    derivative = inverse * (position / first - position / second + 2 / position)
    return inverse, derivative


def evaluate(position, parameters):
    diagonal0, diagonal1, constant, slope = parameters
    inverse0, derivative0 = inverse_factor(position, *CHANNELS[0])
    inverse1, derivative1 = inverse_factor(position, *CHANNELS[1])
    offset = position * position / SCALE - 1
    coupling = constant + slope * offset
    first, second = inverse0 - diagonal0, inverse1 + diagonal1
    value = first * second + coupling * coupling
    derivative = derivative0 * second + first * derivative1 + 4 * coupling * slope * position / SCALE
    partials = (-second, first, 2 * coupling, 2 * coupling * offset)
    return value, derivative, partials


def center(parameters):
    position = iv.mpc('7.144', '-0.057')
    for _ in range(4):
        value, derivative, _ = evaluate(position, parameters)
        update = position - value / derivative
        position = iv.mpc(update.real.mid, update.imag.mid)
    return position


def image(position, rectangle, parameters):
    middle = tuple(value.mid for value in parameters)
    value, derivative, _ = evaluate(position, middle)
    preconditioner = 1 / derivative
    _, _, partials = evaluate(position, parameters)
    _, slope, gradients = evaluate(rectangle, parameters)
    projected = position - preconditioner * value
    for partial, parameter, midpoint in zip(partials, parameters, middle):
        projected -= preconditioner * partial * (parameter - midpoint)
    remainder = 1 - preconditioner * slope
    result = projected + remainder * (rectangle - position)
    sensitivities = tuple(-partial / slope for partial in gradients)
    return result, remainder, sensitivities


def inside(inner, outer):
    return (outer.real.a < inner.real.a and inner.real.b < outer.real.b and
            outer.imag.a < inner.imag.a and inner.imag.b < outer.imag.b)


def contraction(parameters, radii):
    position = center(tuple(parameter.mid for parameter in parameters))
    rectangle = position + iv.mpc(*(iv.mpf([-radius, radius]) for radius in radii)) / UNIT
    result, remainder, gradients = image(position, rectangle, parameters)
    require(inside(result, rectangle), 'failed self-map test')
    require(abs(remainder) < iv.mpf('0.211'), 'failed contraction test')
    return rectangle * UNIT, gradients


def corner_bounds():
    cases = [((1, 1, 0, 0), 7141936, -56717), ((0, 0, 1, 1), 7145494, -56408),
             ((0, 1, 0, 1), 7143566, -57506), ((1, 0, 1, 0), 7143885, -55656)]
    for choices, real, imag in cases:
        parameters = tuple(iv.mpf(side[index]) / 100 for side, index in zip(BOUNDS, choices))
        enclosure, _ = contraction(parameters, [iv.mpf('0.0001')] * 2)
        cell = iv.mpc([real, real + 1], [imag, imag + 1])
        require(inside(enclosure, cell), f'wrong unit cell for {choices}')
        print(f'Corner {choices}: Re in ({real}, {real + 1}), Im in ({imag}, {imag + 1}).')


def partition(bounds, count):
    lower, upper = bounds
    endpoints = [lower * count + index * (upper - lower) for index in range(count + 1)]
    return [iv.mpf([left, right]) / (100 * count) for left, right in zip(endpoints, endpoints[1:])]


def uniform_bounds():
    axes = [partition(side, count) for side, count in zip(BOUNDS, (2, 2, 4, 4))]
    region = iv.mpc([7000000, 7300000], [-140000, -5000])
    for parameters in product(*axes):
        enclosure, gradients = contraction(parameters, (810, 670))
        require(inside(enclosure, region), 'outside search region')
        require(enclosure.imag > -57750 and enclosure.imag < -55390, 'vertical span')
        for sensitivity, sign in zip(gradients, (-1, -1, 1, 1)):
            require(sign * sensitivity.real > 0, 'ambiguous real sensitivity')
    print('64 contractions: real derivative signs (-,-,+,+); Im in (-57750, -55390).')


def main():
    require(all(7 > difference and 49 > threshold * difference for threshold, difference in CHANNELS),
            'sheet chart')
    offset_max = (iv.mpf('7.30')**2 - iv.mpf('0.005')**2) / SCALE - 1
    require(iv.mpf('10.25') - iv.mpf('29.5') * offset_max > iv.mpf('6.37'), 'numerator')
    corner_bounds()
    uniform_bounds()
    path = Path(__file__).resolve().parent / 'submission' / 'pole_box.json'
    left, right, bottom, top = json.loads(path.read_text(encoding='ascii'))['box']
    require(left <= 7141936 and right >= 7145495 and bottom <= -57750 and top >= -55390,
            'submission does not contain the certified geometric box')
    print('Sharp geometric width: 3559. Submitted width:', max(right - left, top - bottom))


if __name__ == '__main__':
    main()
