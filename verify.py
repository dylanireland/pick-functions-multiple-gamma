# Checks for the paper "Multiple gamma functions, Pick functions and Bernstein functions".
# Part 1, exact: Theorem 1.1 at integers z = m > n. Both sides are combinations of log 2, log 3, ... with rational
#         coefficients, and the coefficients are compared.
# Part 2, exact: the identities behind the functional equation in Section 2, at random rational points.
# Part 3, exact: the algebra of Theorem 1.3. For many polynomials Q the partial fractions of z(z-2)...(z-n)/Q(z) are
#         compared with the condition on the zeros of Q.
# Part 4, numerical: the integral formula of Theorem 1.2 for n = 1, 2, 3, 4.
# Python 3.8 or later, no packages. The last line is CONFIRMED, or the program stops with an error.
import cmath
import math
import random
from fractions import Fraction as Q

random.seed(20261224)


def need(condition, text):
    if not condition:
        raise SystemExit('ERROR: ' + text)


def count(n, t):
    "N_n(t) = binomial(floor(t) + n - 1, n) for t >= 1, and 0 for t < 1"
    if t < 1:
        return 0
    k, out = math.floor(t), 1
    for i in range(n):
        out = out * (k + i) // (i + 1)
    return out


def rising(t, n):
    "t (t+1) ... (t+n)"
    out = 1
    for i in range(n + 1):
        out *= t + i
    return out


# ---------------------------------------------------------------- Part 1
def exponents(top_n, top_m):
    "G_n(m+1) = product of p^e_p as a dictionary, from the functional equation"
    table = {(0, m): ({m + 1: 1} if m else {}) for m in range(top_m + 1)}       # G_0(m+1) = m + 1
    for n in range(1, top_n + 1):
        table[n, 0] = {}
        for m in range(1, top_m + 1):
            e = dict(table[n, m - 1])
            for p, c in table[n - 1, m - 1].items():
                e[p] = e.get(p, 0) + c
            table[n, m] = e
    return table


def part_1():
    table, tests = exponents(7, 20), 0
    for n in range(1, 8):
        for m in range(n + 1, 21):
            nodes = list(range(n + 1)) + [m]
            front = 1
            for i in range(n + 1):
                front *= m - i
            # front / ((t+m) t (t+1) ... (t+n)) = sum of part[j] / (t+j)
            part = {}
            for j in nodes:
                product = 1
                for i in nodes:
                    if i != j:
                        product *= i - j
                part[j] = Q(front, product)
            for p in range(2, m + 40):
                left = -sum(part[j] * count(n - 1, p - j) for j in nodes)       # coefficient of log p
                need(left == table[n, m].get(p, 0), 'Theorem 1.1 for n = %d, z = %d, log %d' % (n, m, p))
                tests += 1
    print('Part 1: Theorem 1.1 at integers, %d coefficients agree' % tests)


# ---------------------------------------------------------------- Part 2
def part_2():
    q = lambda n, t: Q(count(n, t)) / rising(t, n)
    for _ in range(3000):
        n, t = random.randint(1, 9), Q(random.randint(97, 4000), 97)
        need(count(n, t) - count(n, t - 1) == count(n - 1, t), 'the rule of Pascal')
        shifted = q(n, t - 1) if t > 1 else 0
        need((t + n) * q(n, t) - (t - 1) * shifted == q(n - 1, t), 'q_n and q_(n-1)')
        z = Q(random.randint(-90, 400), 53)
        a, b = 1, 1
        for i in range(n + 1):
            a, b = a * (z + 1 - i), b * (z - i)
        c = 1
        for i in range(n):
            c *= z - i
        need(a == (z + 1) * c and b == (z - n) * c, 'the factors in front of the integrals')
    print('Part 2: 3000 random points')


# ---------------------------------------------------------------- Part 3
def condition(n, zeros):
    c, ends = sorted(zeros), [0, 2] + list(range(3, n + 1))
    return c[0] == 0 and all(ends[i - 1] <= c[i] <= ends[i] for i in range(1, n))


def good_fractions(n, zeros):
    "is z(z-2)...(z-n)/Q(z) = 1 - sum of A_i/(z-c_i) with c_i >= 0 different and A_i > 0 ?"
    top, bottom = [Q(0)] + [Q(i) for i in range(2, n + 1)], list(zeros)
    for c in list(top):
        if c in bottom:
            top.remove(c)
            bottom.remove(c)
    if len(set(bottom)) < len(bottom) or any(c < 0 for c in bottom):
        return False
    for c in bottom:
        residue = Q(1)
        for p in top:
            residue *= c - p
        for d in bottom:
            if d != c:
                residue /= c - d
        if residue >= 0:
            return False
    return True


def part_3():
    yes = no = 0
    for n in range(1, 8):
        for _ in range(4000):
            if random.random() < 0.5:           # random zeros, often integers
                zeros = [Q(random.randint(0, n)) if random.random() < 0.6 else Q(random.randint(-20, 20 * n + 20), 20)
                         for _ in range(n)]
            else:                               # zeros close to the condition
                zeros = [Q(0)] + [Q(random.randint(20 * (i - 1) - (20 if i == 2 else 1), 20 * i + 1), 20)
                                  for i in range(2, n + 1)]
            answer = good_fractions(n, zeros)
            need(answer == condition(n, zeros), 'Theorem 1.3 for the zeros %s' % zeros)
            yes, no = yes + answer, no + (not answer)
        need(condition(n, [0] * n) == (n <= 2), 'the powers z^n')
    print('Part 3: %d polynomials satisfy the condition, %d do not' % (yes, no))


# ---------------------------------------------------------------- Part 4
def gauss(m):
    out = []
    for i in range(1, m + 1):
        x = math.cos(math.pi * (i - 0.25) / (m + 0.5))
        for _ in range(100):
            p, q = 1.0, x
            for k in range(2, m + 1):
                p, q = q, ((2 * k - 1) * x * q - (k - 1) * p) / k
            slope = m * (x * q - p) / (x * x - 1)
            x -= q / slope
        out.append(((x + 1) / 2, 1 / ((1 - x * x) * slope * slope)))
    return out


GAUSS, SHORT = gauss(12), gauss(4)
LAST = 1500


def stieltjes(n, z):
    "S_n(z), the integral of q_n(t)/(t+z) from 1 to infinity"
    total = 0.0
    for k in range(1, LAST):
        x = -z.real
        if abs(z.imag) < 0.5 and k - 0.5 < x < k + 1.5:
            piece = 0.0                         # a pole close to [k, k+1]: exactly, by partial fractions
            for j in range(n + 1):
                product = z - j
                for i in range(n + 1):
                    if i != j:
                        product *= i - j
                piece += math.log((k + 1 + j) / (k + j)) / product
            product = 1.0
            for i in range(n + 1):
                product *= i - z
            piece += (cmath.log(k + 1 + z) - cmath.log(k + z)) / product
        else:
            piece = sum(w / ((k + x + z) * rising(k + x, n)) for x, w in (GAUSS if k < 60 else SHORT))
        total += count(n, k) * piece
    # the rest: in the mean q_n(t) is close to (1/t - (3n/2)/t^2)/n!
    first = cmath.log(1 + z / LAST) / z if abs(z) > 1e-6 else 1 / LAST
    second = (1 / LAST - first) / z if abs(z) > 1e-6 else 0.5 / LAST ** 2
    return total + (first - 1.5 * n * second) / math.factorial(n)


def density(n, x, last):
    "E_n(x + k) for k = 0, ..., last - 1 and 0 < x < 1, by Theorem 1.1 on (0,1) and the recursion of Section 3"
    row = [None] + [math.log((x + k) / (x + k - 1)) for k in range(1, last)]     # E_0(t), t > 1
    for order in range(1, n + 1):
        new = [rising(x, order) * stieltjes(order, complex(-x)).real]
        c = 0                                   # N_order(t - 1)
        for k in range(1, last):
            c = count(order, k - 1)
            new.append(new[-1] + row[k] + (c * math.log((x + k) / (x + k - 1)) if c else 0.0))
        row = new
    return row


def part_4():
    points = [0.5 + 0j, 2.5 + 0j, 1 + 1j, -1.5 + 0.7j, -4 + 0.2j]
    last, h, worst = 700, 0.075, 0.0
    nodes = []
    for i in range(-46, 47):                    # double exponential rule on (0,1)
        q = math.pi / 2 * math.sinh(i * h)
        x = 1 / (1 + math.exp(-2 * q))
        nodes.append((x, 1 / (1 + math.exp(2 * q)), h * math.pi * math.cosh(i * h)))
    for n in range(1, 5):
        weight = lambda t: 1 / (t * math.prod(t + i for i in range(2, n + 1)) * (math.log(t) ** 2 + math.pi ** 2))
        total, mean, one = [0j] * len(points), 0.0, 0.0
        for x, y, w in nodes:
            if x * y < 1e-13:
                continue
            # t in (0,1): t = exp(-pi tan(pi x/2)), dt / (t (log^2 t + pi^2)) = dx/2, r_n(t) (log^2 t + pi^2) = (t+1) S_n(-t)
            t = math.exp(-math.pi * math.tan(math.pi / 2 * x))
            e = (t + 1) * stieltjes(n, complex(-t)).real
            for i, z in enumerate(points):
                total[i] += w * x * y * 0.5 * e * z / (t + z)
            one += w * x * y * 0.5 * e
            row = density(n, x, last)
            for k in range(1, last):
                r = row[k] * weight(k + x)
                need(r > 0, 'the density is not positive')
                for i, z in enumerate(points):
                    total[i] += w * x * y * r * z / ((k + x) * (k + x + z))
                one += w * x * y * r / (k + x)
                if k >= last - 100:
                    mean += w * x * y * r * (math.log(k + x) ** 2 + math.pi ** 2) / 100
        for i, z in enumerate(points):
            for u, v in GAUSS:                  # t > last, t = last/u
                total[i] += v * mean * z / ((math.log(last / u) ** 2 + math.pi ** 2) * (last + z * u))
            direct = (z - 1) * stieltjes(n, z) / cmath.log(z)
            worst = max(worst, abs(direct - total[i]) * math.factorial(n))
        one += mean / math.pi * math.atan(math.pi / math.log(last))
        need(abs(one * math.factorial(n) - 1) < 0.01, 'the integral of r_n(t)/t is not close to 1/n!')
    need(worst < 1e-5, 'Theorem 1.2, deviation %.1e' % worst)
    print('Part 4: Theorem 1.2 for n = 1, 2, 3, 4 at %d points, largest deviation %.0e' % (len(points), worst))


if __name__ == '__main__':
    part_1()
    part_2()
    part_3()
    part_4()
    print('CONFIRMED')
