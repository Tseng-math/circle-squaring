"""Certify the five-point obstruction uniformly on the parameter box."""
from fractions import Fraction as F
from math import isqrt, factorial
from itertools import combinations


def test(ok):
    if not ok:
        raise AssertionError("failed bound")


def add(z, w):
    return z[0]+w[0], z[1]+w[1]


def neg(z):
    return (-z[0], -z[1])


def sub(z, w):
    return add(z, neg(w))


def conj(z):
    return z[0], -z[1]


def mul(z, w):
    x, y = z
    a, b = w
    return (x*a-y*b, x*b+y*a)


def size(z):
    return z[0]*z[0]+z[1]*z[1]


def upper(z):
    d = 10**8
    a = isqrt(int(size(z)*d*d))+1
    test(size(z)*d*d <= a*a)
    return F(a, d)


def normmax(z):
    return max(map(abs, z))

S = 2**26
X = (322748, 16645234, 244029, 16484890, -4315063, -4567735, -113754672, -91138556)
W = (1941, 3687, 1758, 8305, 1880, 2538, 12870, 10517)
x = [F(a, S) for a in X]
w = [F(a, S) for a in W]
t = [(x[0], x[1]), (-x[2], -x[3]), (x[4], -x[5])]
d = [w[0]+w[1], w[2]+w[3], w[4]+w[5]]
u = [(1, 0), (F('-.12396069'), F('-.99228713')), (F('.21112525'), F('-.97745902'))]
alpha = [0, w[6]+F(1, 10**7), w[7]+F(1, 10**7)]
for i in [1, 2]:
    angle = x[i+5]
    poly = (0, 0)
    term = (1, 0)
    for k in range(25):
        poly = add(poly, term)
        term = mul(term, (0, angle/(k+1)))
    test(sum(map(abs, sub(poly, u[i])))+abs(angle)**25/factorial(25) < F(1, 10**7))


def flip(z, i):
    return conj(z) if i == 1 else z


def g(i, ball):
    z, r = ball
    return add(t[i], mul(u[i], flip(z, i))), r+d[i]+alpha[i]*upper(z)


def inv(i, ball):
    z, r = ball
    y = sub(z, t[i])
    return flip(mul(conj(u[i]), y), i), r+d[i]+alpha[i]*upper(y)

A = ((F(29, 500), F(203, 500)), F(0))
B = inv(2, g(1, A))
C = inv(2, g(0, B))
D = inv(0, g(2, A))
E = inv(0, g(2, D))
points = [A, B, C, D, E]
bad = [[0], [1], [0, 1], [1], [1, 2]]
for (z, r), (q, s) in combinations(points, 2):
    test(normmax(sub(z, q)) > r+s+F(1, 10))

radii = [4102, 4748, 3855, 3723, 5636]
margins = [6539, 5338, 5005, 6012, 5535]
for label, ball, skip, cap, minimum in zip(['A', 'B', 'C', "D'", 'E'], points, bad, radii, margins):
    bound = upper(ball[0])+ball[1]
    test(bound < F(cap, 10000) < F(564, 1000))
    mins = []
    for i in skip:
        z, r = g(i, ball)
        lower = normmax(z)-r
        test(lower > F(minimum, 10000) > F(1, 2))
        mins.append(lower)
    print(label, '  |point| < %d/100000, excluded norm > %d/100000' %
           (int(bound*100000)+1, int(min(mins)*100000)))

test(F(564, 1000)**2 * F(314159266, 10**8) < 1)
images = [g(0, B), g(1, A), g(2, A), g(2, D)]
for z, r in images:
    test(normmax(z)+r < F(42, 100))

for (z, r), (q, s) in combinations(images, 2):
    test(normmax(sub(z, q)) > r+s+F(1, 10))

print('PASS five distinct disk points and exactly four possible images.')
