"""Rational enclosures for the lattice counts, Gaussian flux and transform errors."""
from fractions import Fraction as F
from math import factorial, isqrt, gcd


def check(b):
    if not b:
        raise ArithmeticError("a bound failed")


def invtan(x):
    # alternating bounds for atan(1/x)
    terms = [F((-1)**i, (2*i+1) * x**(2*i+1)) for i in range(42)]
    return sum(terms), sum(terms[:-1])


def root_bounds(x, precision=75):
    d = 10**precision
    x = F(x)
    v = isqrt(x.numerator * (d*d) // x.denominator)
    return F(v, d), F(v+1, d)


def expneg_upper(x):
    # bound e^(-x) from above for x>=0
    check(x >= 0)
    return 1 / sum(F(x**k, factorial(k)) for k in range(24))


def theta_upper(x):
    return 1 + 2 * (sum(expneg_upper(x * (i*i)) for i in range(1, 5))
                    + expneg_upper(25*x)/(1-expneg_upper(11*x)))


lo5, hi5 = invtan(5)
lo239, hi239 = invtan(239)
pi0, pi1 = 16*lo5-4*hi239, 16*hi5-4*lo239
check(pi0 > F('3.14159265358979323846264338327950288'))
check(pi1 < F('3.14159265358979323846264338327950289'))
W = 2**40
check(14349402264900 < 41*W/pi1 < 41*W/pi0 < 14349402264901)
a, b = root_bounds(5)
rho0, rho1 = (15+a)/110, (15+b)/110
check(1271795783761 < (1+rho0)*W < (1+rho1)*W < 1271795783762)
# Alpha and beta share the indicated continued fraction cylinder.
q, r = 6, 13
for _ in range(150):
    q, r = r, q+r

check(r*r > 10**62)
rho0 -= F(1, 10**62)
rho1 += F(1, 10**62)
num = 42061561 * 2**64 + 9590152638306911157
check(num < rho0*2**92 < rho1*2**92 < num+1)
check(1271795783761 < (1+rho0)*W < (1+rho1)*W < 1271795783762)
Q = 43174
P = 6765
check(gcd(P, Q) == 1)
step = max(abs(rho0-F(P, Q)), abs(rho1-F(P, Q)))
check(step < F(24, 10**11))
check(F(1, 2*Q)+(1152+44+2)*step < F(12, 10**6))
print("pi, radius, frequencies and mesh PASS")

# theta(t) = sum_{n in Z} exp(-t*n*n).
check((theta_upper(pi0**2/2)*theta_upper(2*pi0**2))**2 < F(11, 10))
top = F(0)
for j in range(100, 1200):
    low, high = F(j, 100), F(j+1, 100)
    a = theta_upper(low/2)*theta_upper(2*low)
    ratio = (a*a-1) * high**2 / F('3.14159')**2
    top = max(top, ratio)

check(top < F('1.037'))
print("theta PASS, rational interval upper bound below", (int(top*10**6)+1)/10**6)

# Gamma(s) by termwise integration on [0,16] of the even-degree
# Taylor majorant of exp(-u), followed by the tail <= exp(-16).
for k, limit in ((1, F('3.626')), (3, F('1.226'))):
    s = F(k, 4)
    v = sum(F((-16)**j * 2**k, factorial(j))/(s+j) for j in range(101))
    v += expneg_upper(F(16))
    check(v < limit)
    print("Gamma(%d/4) below"%k, float(limit))

# Bound the Gaussian sums by one-sided rational arithmetic.


def sqrtlo(x):
    return root_bounds(x)[0]


def sqrthi(x):
    return root_bounds(x)[1]


def Z(a, b, g):
    # Gamma(1-g/2) factor in the weighted Gaussian sums
    gam = F('3.626') if g == F(3, 2) else F('1.226')
    power = sqrtlo(sqrtlo(a))**(4-2*g)
    return F('1.10')*pi1**2*gam/(power*b)


chi0 = 2*pi0**2
chi1 = 2*pi1**2
g1, g0 = F(3, 2), F(1, 2)
D = F('0.63')
C = F('1.26')
V = F('3.90')
R = sqrthi(41/pi0)
c0 = 2*pi1*R*C
check(c0 < F('28.61'))
check(sqrthi(R)/pi0/(1-F('0.75')/(2*pi0*F('3.61'))) < D)
check(2*sqrthi(R)/(1-F('0.25')/(2*pi0*F('3.61'))) < V)
check(R < F('3.62') and (F('3.61'))**2*pi1 < 41)
check(sqrthi(pi1/2)+F(1, 1000)/F('3.61') < C)
check(F(9, 100)**3 < F(192**4, 10**9))
inv_e = expneg_upper(F(1))


def zmax(d):
    return max(1, chi1/d*expneg_upper(1+d/chi1))


def bpair(a, b, d):
    b1 = D*2*pi1*sqrthi(inv_e/(2*d))*Z(a, b, g1)
    b0 = C*V*zmax(d)*Z(a, b, g0)
    return b1+b0


B = bpair(chi0, 14, chi0-14)
L = D*4*pi1**2*inv_e/(chi0-10)*Z(chi0, 10, g1)+C*V*2*zmax(chi0-10)*Z(chi0, 10, g0)
check(B < F('1.47') and B/F('.3')+c0*F('.09') < F('7.40'))
check(L/F('.3')+2*c0*F('.09') < F('15.90'))
check((F(3, 4)*16*44/F('.48'))**3 < 192**4)
check((F('22.5')/F('.154'))**3 < 192*2**14)
check(bpair(5, 3, 2) < 33)
check(33*expneg_upper((chi0-5)*F('.94')**2) < F('.00008'))
check(Z(chi0, chi0, g1) < F('.95') and Z(chi0, chi0, g0) < F('.073'))
print("Gaussian bounds PASS", float(B/F('.3')+c0*F('.09')), float(L/F('.3')+2*c0*F('.09')))

# Numerical ranges of finite Fourier blocks
Hs = [251738, 634340, 1598437, 4027810, 8931511, 22505998, 56711561, 129912889, 300079970,
    756154143, 1633190608, 3600959645, 8065644189, 15243112342]

for j, H in enumerate(Hs):
    A = 192*2**j
    check(F(A**4, H**3) > F('.004')**3)
    check(A*H < F(2**92, 10**11))
    check(H < 16*10**9)
    check((F('.75')/(2*pi0*F('3.61')*A/3-F('.75'))) < F('.11')/A)

check(F('5.76')**3 < 192 and F('.794')**3 > F(1, 2))
check(F('1')/(sqrtlo(F('.004'))*F('5.76')*(1-F('.794'))) < F('13.4'))
check(F('0.00008')/sqrtlo(F('.004'))*3/F('5.76') < F('.0007'))
check(F('1.47')*F('.11')*2/sqrtlo(F('.004'))*F(3, 4)/(192*F('5.76')) < F('.0036'))
check(F('13.4')*(F('.95')*F('.00005')+F('.073')*F('.0012')) < F('.002'))
print("finite block ranges PASS")

# Integer constants and quantitative error budgets for the integer verifiers.
S = 2**56
u = F(1, S)
rootR = sqrthi(R)
Rlo = sqrtlo(41/pi1)


def floorcheck(n, scale, low, high):
    check(n < scale*low <= scale*high < n+1)


floorcheck(226375608064910088, S, pi0, pi1)
floorcheck(1422359894497287770, S, chi0, chi1)
floorcheck(136958267366505842, S, sqrtlo(Rlo), rootR)
floorcheck(8330033107755285525, 2**61, Rlo, R)
floorcheck(3822774092815105, S, 1/(6*pi1), 1/(6*pi0))
check(pi1**2 < 10)
check(2*F(1, 23)*(1+F(1, 23**3))/(1-F(1, 23**3))**3 < F(1, 10))
check(expneg_upper(pi0) < F(1, 23))
z = F(1, 400)
check(expneg_upper(F(6)) < z)
check((1+2*z/(1-z**3))**2 * (1+2*z**4/(1-z**12))**2 - 1 < 5*z)
check(5*12**2*z < F('1.1')*pi0**2)
check(6*2500*6**4*expneg_upper(F(36)) < F('1.10')*pi0**2)
check(2*(theta_upper(chi0*192**2/2)**2-1) < F(1, 10**100))
print("fixed constants, theta tails and aliases PASS")

# The exponential subroutine has absolute error < 10^-14.
check(F(5, 8)**21/factorial(21) < u)
check((F(2)/(1-F(5, 8)) + 1) < 9)
check((64*9+63)*u < F(1, 10**14))
# Near kernel: quadrature, exponent argument, arithmetic, final division.
check(F(768)/pi0 < 245)
simp = F(245, 180*2*10**12)
check(simp+(2*(F(1, 10**14)+u)+u)/(2*pi0)+6*u+F(1, 2**43) < F(1, 10**12))
check(4096**4 >= 64*10**12)
check(F(2305, 2)**2/192**2 < 40)
check(6*4096*S*3822774092815105 < 2**127)
tail = 5*4*(1+F(192**2, 1152))*(2+sqrthi(2*pi1)*192)*expneg_upper(F(18))/(2*pi0*1152)
check(tail < F(2, 10**6))
check(1/(2*pi0*F('64.5')) < F('.0025'))
check(F('64.5')/(4*pi0*192**2)+F(1, 10**12) < F('.00014'))
check(tail+5*2305**2*F(1, 10**12)+3*F('.00014') < F('.0005'))
Pmod = 4179340454199820289
check(pow(2851580052554115727, 4096, Pmod) == Pmod-1)
check(2*1024*10*2**43 < Pmod < 2**62 and (Pmod-1)%(8192**2) == 0)
print("near error below 0.0005, integer transform PASS")

# Finite Fourier coefficients. Repeat the basis checks independently.
Rmax = 23*10**9
check(2*(16*10**9)**2 < Rmax**2 and Rmax**2*2**58 < 2**127)
for j, H in enumerate(Hs):
    A = 192*2**j
    check(F(A, H) < F('.001'))
    q, p, r, s = 6, 1, 13, 2
    while r*r < A*H:
        q, p, r, s = r, s, q+r, p+s
    check(abs(q*s-r*p) == 1)
    for x, y in [(q, p), (r, s)]:
        d = abs(x*num-y*2**92)
        check(d+x <= 2**92 and (d+x)*H < 255*2**92 and x < 256*A and x < 10**9)
        check((d+x)*H < 2**127)

check(20*10**9 * 2**92 + (16*10**9)*num < 2**127)
check(F(786, 1000)**22/factorial(22) < u)
check((1+F('1e-10'))*(1+F('1e-9'))*(1+F('2e-9')) < 1+F('5e-9'))
check(F(1)/(1-F('1e-9')-F('2e-15')) < 1+F('2e-9'))
check((1+F('1e-10'))*(1+F('1e-9'))*2*rootR < F('3.81'))
check((1+F('1e-9'))*2*rootR*C < F('4.8'))
check(2*pi1*(R/2**29+F(Rmax, 2**61)+u)+50*u < F(1, 10**6))
check(F(64)/(64-F(1, 2**29)) < 1+F(1, 10**10))
check(F(8)/(8-F(2, 2**29)) < 1+F(1, 10**9))
check(F('.951')**2*chi1 < 18)
check(2*F('.951')**2*chi1 < 36)
check(2*(2*F('1.1e-11')*chi1+24*u) < F(1, 10**9))
check(2*(2*u*chi1+24*u) < F(2, 10**15))
# Simpson fourth derivatives on 1 <= w <= 2 and 0 <= p <= 40
g2 = 160**2+2*40
g3 = 160**3+12*40**2*2
g4 = 160**4+48*40**3*4+12*40**2
for j, M, limit in [(0, g4, 2), (1, 2*g4+4*g3, 3), (2, 4*g4+16*g3+12*g2, 6)]:
    check(M < [670000000, 1400000000, 2800000000][j])
    check(F(M, 180*2048**4)+F(9*2**j, 8*1024**2)
          +F(12, 10**9)+F(1, 10**12) < F(limit, 10**6))

check(F(73+2+18*6, 10**6)+F(4, 10**9)+10*u < F('.00019'))
check(F(2+3, 10**6)+2*F('1.1e-11')+10*u < F('.000006'))
check(2*C*rootR < F('4.8') and 2*rootR < F('3.81'))
check(F('4.8')*(F('.00019')+73*F('5e-9')) < F('.0012'))
check(F('3.81')*(F('.000006')+2*F('5e-9')) < F('.00005'))
check(F('4.8')*(73*F('1e-14')+5*u) < F('4e-12'))
check(F('3.81')*(2*F('1e-14')+5*u) < F('8e-14'))
check(F('4e-12')/8000 + F('8e-14')*F(3, 8)+F(3, 2**60) < F('1e-13'))
check((1+50*u)**18-1 < F('4e-14'))
check((1+50*u)**18*sqrthi(2) < 2)
check(14*F('4e-14')+F(220000*512**2*2, 2**60) < F('1e-6'))
print("Verified the bounds for the Fourier coefficients and transforms.")
