"""Verify the integer totals and the mode counts in the Gaussian estimates."""
from fractions import Fraction as F
from pathlib import Path
import re
import sys


def require(condition, message):
    if not condition:
        raise ValueError(message)


def values(pattern, path):
    data = Path(path).read_text(encoding="utf-8")
    return [tuple(map(int, row)) for row in re.findall(pattern, data, re.MULTILINE)]


def long_times(path):
    pattern = (r"^block (\d+) A \d+ rows (\d+) mesh \d+ mean (\d+) "
               r"mass \d+ sample (\d+) interpolation (\d+) bound (\d+)$")
    blocks = values(pattern, path)
    require(blocks == [
        (0, 1862, 21820782, 76705126, 2196832, 100722740),
        (1, 2340, 17319167, 55962208, 1394963, 74676338),
        (2, 2948, 13746229, 42683323, 1694072, 58123624),
        (3, 3717, 10910386, 26217057, 2137929, 39265372),
        (4, 4126, 9840432, 19101654, 304308, 29246394),
        (5, 5194, 7810356, 14745172, 379011, 22934539),
        (6, 6546, 6199084, 11346867, 487119, 18033070),
        (7, 7491, 5412238, 7502439, 274864, 13189541),
        (8, 8660, 4686214, 4512587, 320340, 9519141),
        (9, 10905, 3719450, 3902612, 418392, 8040454),
        (10, 11771, 3444151, 2580404, 220239, 6244794),
        (11, 12984, 3124143, 1894609, 261524, 5280276),
        (12, 14531, 2789588, 1373742, 142291, 4305621),
        (13, 13744, 2952130, 980618, 148450, 4081198),
    ], "long-time table")
    for j, rows, origin, grid, interpolation, bound in blocks:
        require(origin + grid + interpolation == bound, f"block {j}")
    widths = [2*row[1]-1 for row in blocks]
    require(sum(widths) == 213624, "signed row count")
    require(sum(w*w-1 for w in widths) == 4301648584, "mode count")
    total = sum(row[-1] for row in blocks)
    require(total == 393663102, "block total")
    return F(total, 10**9)


def short_times(path):
    tiles = values(r"^tile (\d+) max (\d+) per step ", path)
    require([k for k, _ in tiles] == list(range(64)), "tile indices")
    grouped = [max(m for _, m in tiles[i:i+8]) for i in range(0, 64, 8)]
    require(grouped == [54454282, 53281269, 53105244, 53311351,
                        53209742, 53699675, 52867483, 52979478],
            "short-time table")
    peak = max(grouped)
    require(tiles[7][1] == peak, "maximizing tile")
    return F(peak, 44 * 10**6)


def capacity(block_sum, walk_mean):
    """Propagate the certified upper bounds to the edge capacity."""
    # Omitted modes, Bessel remainder, two coefficient errors, nonzero
    # aliases at radius zero, transform error and the infinite tail.
    errors = ("0.0007", "0.0036", "0.002", "0.0005", "0.00001", "0.00001", "0.154")
    long_bound = block_sum + sum(map(F, errors))
    require(long_bound == F("0.554483102") < F("0.555"), "long-time flux")
    require(walk_mean + F("0.0005") < F("1.239"), "short-time flux")

    radius, cost = F("0.37"), F("0.24")
    require(F("0.555") <= radius + cost, "range of the constant flux")
    require((F(44 * 12) / (2 * cost))**3 < 192**4, "variation along a walk")
    limit = F("1.239") + cost
    margin = F(3, 2) - limit
    require(limit == F("1.479") and margin == F("0.021"), "edge capacity")
    require(F(3, 200) < margin, "common support of the internal plans")
    print("Flux at most 1.479 per edge. Capacity margin at least 0.021.")


if __name__ == "__main__":
    capacity(long_times(sys.argv[1]), short_times(sys.argv[2]))
    print("Verified 14 time intervals, all mode counts and 64 walk tiles.")
