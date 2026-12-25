# Second check for the paper "Multiple gamma functions, Pick functions and Bernstein functions". No code of verify.py.
# The functions g_n = log G_n are computed only from their definition: g_0 = Log, g_n(z+1) = g_n(z) + g_{n-1}(z),
# g_n(1) = 0, and smoothness at infinity (Newton interpolation at large integers, as in the formula of Gauss for Gamma).
# Then the statements of the paper are tested with floating point numbers at many points.
# Python 3.8 or later, no packages. The last line is CONFIRMED, or the program stops with an error.
import cmath
import math
import random

random.seed(20261224)
SHIFT = 50                                  # how far a point is moved to the right
EXTRA = 9                                   # additional differences of the logarithm
TOP = 9                                     # largest order
LOG = [0.0] + [math.log(i) for i in range(1, 260)]
AT = [LOG[:]]                               # AT[n][m] = g_n(m) for integers m >= 1
for _ in range(TOP):
    row = [0.0, 0.0]
    for m in range(1, 259):
        row.append(row[m] + AT[-1][m])
    AT.append(row)


def need(condition, text):
    if not condition:
        raise SystemExit('ERROR: ' + text)


def g(n, z, real=False):
    "g_n(z) for z outside (-inf,0]; with real=True the number log|G_n(z)| for real z"
    log = (lambda w: math.log(abs(w))) if real else cmath.log
    x = z if real else z.real
    steps = SHIFT + max(0, int(-x) + 1)
    base = steps + int(round(x))
    rest = z + steps - base
    values, diff = LOG[base:base + EXTRA + 1], []
    while values:
        diff.append(values[0])
        values = [b - a for a, b in zip(values, values[1:])]
    row = [log(z + i) for i in range(steps + 1)]
    for order in range(1, n + 1):
        far, c = 0.0, 1.0
        for i in range(order + EXTRA):
            far += c * (AT[order - i][base] if i <= order else diff[i - order])
            c = c * (rest - i) / (i + 1)
        new = [far]                         # the value at z + steps, then back with the functional equation
        for i in range(steps - 1, -1, -1):
            new.append(new[-1] - row[i])
        row = new[::-1]
    return row[0]


def count(n, t):
    "N_n(t)"
    if t < 1:
        return 0.0
    out = 1.0
    for i in range(n):
        out = out * (math.floor(t) + i) / (i + 1)
    return out


def known_values():
    for x in (0.25, 1.5, 4.75, 9.3):
        need(abs(g(1, x + 0j) - math.lgamma(x)) < 1e-9, 'log Gamma')
    glaisher = 0.2487544770337843           # log A
    half = math.log(2) / 24 + 0.125 - 1.5 * glaisher - math.log(math.pi) / 4
    need(abs(g(2, 0.5 + 0j) - half) < 1e-8, 'G(1/2) for the Barnes G-function')
    table = [[1, 1, 2, 6, 24, 120], [1, 1, 1, 2, 12, 288], [1, 1, 1, 1, 2, 24]]
    for n in (1, 2, 3):
        for m in range(1, 7):
            need(abs(math.exp(g(n, complex(m)).real) - table[n - 1][m - 1]) < 1e-5, 'table of the introduction')
    print('log Gamma, the Barnes G-function at 1/2 and the table of the introduction agree')


NODES = [(0.5 + 0.5 * x, 0.5 * w) for x, w in (
    (-0.9602898564975363, 0.1012285362903763), (-0.7966664774136267, 0.2223810344533745),
    (-0.5255324099163290, 0.3137066458778873), (-0.1834346424956498, 0.3626837833783620),
    (0.1834346424956498, 0.3626837833783620), (0.5255324099163290, 0.3137066458778873),
    (0.7966664774136267, 0.2223810344533745), (0.9602898564975363, 0.1012285362903763))]


def formula(n, z):
    "the right side of Theorem 1.1 by numerical integration, the end extrapolated from three partial integrals"
    partial, total = [], 0.0
    for k in range(1, 1601):
        for x, w in NODES:
            t = k + x
            product = t + z
            for i in range(n + 1):
                product *= t + i
            total += w * count(n, t) / product
        if k in (400, 800, 1600):
            partial.append(total)
    a, b, c = partial
    a, b = 2 * b - a, 2 * c - b
    total = (4 * b - a) / 3
    for i in range(n + 1):
        total *= z - i
    return total


def theorem_1():
    worst = 0.0
    for n in range(1, 6):
        for z in (0.3 + 0.4j, -0.6 + 0.3j, 1.5 + 0j, 0.7 - 0.6j, 3.4 + 2j, -2.3 + 1.1j):
            left = g(n, 1 + z)
            worst = max(worst, abs(left - formula(n, z)) / (1 + abs(left)))
    need(worst < 2e-6, 'Theorem 1.1')
    print('Theorem 1.1 at 30 points: largest deviation %.0e' % worst)


def density():
    smallest = 1e9
    for n in range(1, 8):
        for j in range(40):
            for x in (0.02, 0.1, 0.3, 0.5, 0.7, 0.9, 0.98):
                t = j + x
                smallest = min(smallest, count(n, t) * math.log(t) + (-1) ** (n - 1) * g(n, 1 - t, True))
    need(smallest > 0, 'the density is not positive')
    print('E_n(t) at 1960 points, n = 1, ..., 7: smallest value %.4f' % smallest)


def quotient(n, zeros, z):
    "the imaginary part of log G_n(z+1) / (Q(z) Log z) and a bound for its error (rounding and interpolation)"
    below = cmath.log(z)
    for c in zeros:
        below *= z - c
    error = 1e-14 * AT[n][SHIFT + int(abs(z)) + 2] + 1e-8 * abs(z) ** n
    return (g(n, 1 + z) / below).imag, error / abs(below)


def interlaces(n, zeros):
    "the condition of Theorem 1.3 on the sorted zeros of Q"
    c = sorted(zeros)
    ends = [0, 2] + list(range(3, n + 1))
    return c[0] == 0 and all(c[i] <= ends[i] and c[i] >= ends[i - 1] for i in range(1, n))


def points(zeros):
    "points of the upper half plane, many of them near the critical ones"
    out = [cmath.rect(10 ** random.uniform(-3, 1.5), random.uniform(0.03, math.pi - 0.03)) for _ in range(60)]
    for c in list(zeros) + [0]:
        out += [c + cmath.rect(r, a) for r in (1e-3, 0.03) for a in (0.2, 0.8, 1.6, 2.4, 2.9)]
    return out + [complex(-t, 1e-3) for t in (0.05, 0.4, 0.8, 1.3, 2.4, 3.6, 5.5, 9.5)]


def never_negative(n, zeros):
    return all(value > -error for value, error in (quotient(n, zeros, z) for z in points(zeros)))


def clearly_negative(n, zeros):
    return any(value < -5 * error for value, error in (quotient(n, zeros, z) for z in points(zeros)))


def theorem_3():
    good = bad = 0
    for n in range(1, 7):
        need(never_negative(n, [0] + list(range(2, n + 1))), 'F_n is not a Pick function')
        for _ in range(25):
            zeros = [0] + ([random.uniform(0, 2)] if n > 1 else []) + [random.uniform(i - 1, i) for i in range(3, n + 1)]
            need(interlaces(n, zeros) and never_negative(n, zeros), 'Theorem 1.3, a polynomial that should work')
            good += 1
    for n in range(1, 7):
        for _ in range(60):
            zeros = [round(random.uniform(-1, n + 1), 1) if random.random() < 0.6 else random.randint(0, n) for _ in range(n)]
            if interlaces(n, zeros):
                continue
            need(clearly_negative(n, zeros), 'Theorem 1.3, a polynomial that should not work: %d %s' % (n, zeros))
            bad += 1
    for n in range(3, 7):
        need(clearly_negative(n, [0] * n), 'z^n should not work')
    print('Theorem 1.3 for n = 1, ..., 6: %d polynomials with zeros in the right order, %d others' % (good, bad))


if __name__ == '__main__':
    known_values()
    theorem_1()
    density()
    theorem_3()
    print('CONFIRMED')
