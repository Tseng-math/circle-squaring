"""Rational estimates and forced moves for the four-motion construction."""
import sys
from fractions import Fraction as F
from pathlib import Path

if not __debug__:
    raise SystemExit("This verification requires Python assertions.")


def atan_part(m, n):
    return sum(F((-1)**j, (2*j+1)*m**(2*j+1)) for j in range(n))


lo = F(314159265, 10**8)
hi = F(314159266, 10**8)
# Machin's identity, alternating series. Even number of terms is a lower bound.
assert lo < 16*atan_part(5, 8) - 4*atan_part(239, 3)
assert 16*atan_part(5, 9) - 4*atan_part(239, 4) < hi
L = F(649273, 10000)
R, side, r2 = F(455, 100), F(806, 100), F(1415, 1000)
assert 587**2+552**2 == 649273 and L < R**2*lo and L < side**2
assert r2**2 > 2 and 4*(2*hi*R+4*side)*r2/2 < 175 and 2*(hi+4) < 15
s = F(1000, 2236)
assert 5*s*s > 1
rows = [list(map(int, row.split())) for row in Path(sys.argv[1]).read_text().splitlines()[1:]]
assert [r[0] for r in rows] == list(range(7, 15))
assert all(len(r) == 6 and r[2] <= r[3] and r[4] <= r[5] for r in rows)
assert [r[1] for r in rows] == [1024, 512, 256, 128, 48, 24, 12, 6]
assert [max(map(abs, r[2:])) for r in rows] == [238, 668, 2015, 8896, 49245, 198934, 992410, 4467646]
tail = 175*s**15/(1-s) + F(15, 5**15)/F(4, 5)
assert tail < F(1814, 10**6)
assert sum(F(max(map(abs, row[2:])), 5**row[0]) for row in rows)+tail < F(12, 1000)
assert 24707000**2*5 > 2*39062500**2
assert (F(100, 100)**2+F(79, 100)**2) < F(128, 100)**2
assert (F(123, 100)**2+F(42, 100)**2) < F(131, 100)**2
assert F(131, 100)+side*r2/2 < F(702, 100)
assert F(702, 100)**2*5 < 16**2
assert (side*r2/2)*100 < 571
assert 2*100**2 < 142**2
print('PASS rational enclosures and series tail < 0.012')

# Four degree-one witnesses. All coordinates in hundredths.
D = (-100, -79)
Q = (-123, -42)


def disk(x, y):
    a = F((x-D[0])**2+(y-D[1])**2, 10000)
    assert a*hi < L or a*lo > L
    return a*hi < L


def square(x, y):
    a, b = x-Q[0], y-Q[1]
    value = 2*max(abs(587*a+552*b), abs(587*b-552*a))
    assert value != 649273
    return value < 649273


def direct(x, y):
    return [(x, y), (x+100, y), (y, -x), (F(-4*x+3*y-1900, 5), F(-3*x-4*y-1800, 5))]


def inverse(x, y):
    return [(x, y), (x-100, y), (-y, x), (F(-4*x-3*y-2600, 5), F(3*x-4*y-300, 5))]


assert disk(-40, 360)
assert [square(*p) for p in direct(-40, 360)] == [1, 0, 0, 0]
for j, q in enumerate([(400, -50), (-100, 450), (-600, 0)], 1):
    assert square(*q)
    assert [disk(*p) for p in inverse(*q)] == [k == j for k in range(4)]

print('PASS all four edge types are forced somewhere')
