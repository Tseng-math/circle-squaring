"""Rational bounds and the counts for all eight isometry cases."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import re
import sys


def require(test, what):
    if not test:
        raise ValueError(what)


def partial(n, d):
    return sum(F((-1)**k, (2*k+1)*d**(2*k+1)) for k in range(n))


def check_constants():
    lo = 16*partial(8, 5) - 4*partial(3, 239)
    hi = 16*partial(9, 5) - 4*partial(4, 239)
    require(F(314159265, 10**8) < lo < hi < F(314159266, 10**8), "Machin bounds")
    S = 2**26
    rl = S*56418958//10**8
    ru = S*56418959//10**8 + 1
    require((rl, ru) == (37862121, 37862123), "radius constants")
    require(rl**2*314159266 < S**2*10**8 < ru**2*314159265, "radius bounds")
    require(2*ru**2 < S**2, "diameter")
    require(ru**2-(S//2)**2 < (S*262//1000)**2 and ru < S*565//1000, "corner bounds")
    # exp(4) < 55 by bounding the tail geometrically.
    require(sum(F(4**k, factorial(k)) for k in range(20))+
            F(4**20, factorial(20))/(1-F(4, 21)) < 55, "exp(4)")
    require(F(24*55, 2**48)+F(4**25, factorial(25)) < F(1, S), "unit")
    require(2*(S+104)**2*4 < 9*S**2, "root shift")
    require(6*2**60 < 2**63 and (30*S)**2 < 2**63, "integer range")

    require(F(ru, S)+F(708, 1000) < F(128, 100) and 2*708**2 > 1000**2, "last center")
    require(2*22+1 == 45, "equal-orientation tree size")
    require(3*(2**6-1) == 189 and 1+3*(2**5-1) == 94, "tree size")
    require(8*(2**14)**2 == 2**31 and 3*(2**31)*8*S == 3*2**60, "row bounds")
    require(3*6+2+2+64+22 <= 128, "rotation roundoff")
    require(2**26%2**14 == 0, "normal quantization")
    require(8+6+F(86, S)+3*F(283, 100) < 23 and F(283, 100)**2 > 8, "column bounds")
    require(4096+4*1024+6*(4096-16) >= 24000, "number of probes")


def get_counts(text):
    pattern = (r"Mask (\d+) case (\d+): visits (\d+), geometric exclusions (\d+), "
               r"tree exclusions (\d+), unresolved (\d+), depth (\d+), maximum nodes (\d+),")
    found = [tuple(map(int, row)) for row in re.findall(pattern, text)]
    require([(a, b) for a, b, *_ in found] == [(a, b) for a in range(4) for b in range(2)], "eight cases")
    for mask, case, t, g, r, unresolved, depth, size in found:
        require(unresolved == 0 and t == 2*(g+r)-1, "incomplete traversal")
        require(0 < depth <= 60, "bisection depth")
        require(0 < size <= (22 if mask == 0 else 27), "conflict tree bound")
    return found


check_constants()
summary = get_counts(Path(sys.argv[1]).read_text(encoding="utf-8"))
require(summary == [
    (0, 0, 6017559, 356610, 2652170, 0, 48, 22),
    (0, 1, 5030655, 330020, 2185308, 0, 48, 22),
    (1, 0, 7598137, 417897, 3381172, 0, 50, 24),
    (1, 1, 5144179, 369056, 2203034, 0, 59, 27),
    (2, 0, 7561107, 419247, 3361307, 0, 49, 24),
    (2, 1, 4368993, 303992, 1880505, 0, 52, 21),
    (3, 0, 9929475, 509950, 4454788, 0, 53, 22),
    (3, 1, 6236105, 437599, 2680454, 0, 60, 27)
], "table of exclusions")
total = sum(row[2] for row in summary)
require(total == 51886210, "number of boxes")
print(f"Verified eight cases and {total:,} boxes with no unresolved leaves.")
print(f"The largest conflict tree has {max(row[-1] for row in summary)} nodes.")
