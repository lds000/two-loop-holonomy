"""Bound predictions using just the eight input rows, before unblinding. No hardware jobs."""

from itertools import product
import argparse
import csv
from math import sqrt, log
from study4_lab import PAIRS, WORDS


def cubic_roots(k):
    # lambda(3-lambda)(5-lambda) = k on three monotone branches
    roots = []
    for start, end, rising in ((0, 1, True), (4 / 3, 3, False), (5, 6, True)):
        for _ in range(65):
            mid = (start + end) / 2
            if (mid * (3 - mid) * (5 - mid) < k) == rising:
                start = mid
            else:
                end = mid
        roots.append((start + end) / 2)
    return roots


def bounds(intervals):
    # Both D and P(BBA) are separately affine in x,y,z,r. Their extrema are at corners.
    corners = list(product(*intervals))
    ds = [
        2 * (1 - 2 * x) * (1 - 2 * z) - (1 - 2 * r) - (1 - 2 * y)
        for x, y, z, r in corners
    ]
    p = [r + (y - x) * (3 - 4 * z) for x, y, z, r in corners]
    a, b = intervals[2]
    q = [z * (3 - 4 * z) ** 2 for z in (a, b, 0.25, 0.75) if a <= z <= b]
    lo, hi = (intervals[0][i] + intervals[1][i] for i in range(2))
    upper = min(4 * intervals[0][1] * intervals[1][1], hi**2, max(ds))
    lower = max(0, min(ds))
    if lower > upper + 1e-12 or min(p) > 1 + 1e-12 or max(p) < -1e-12:
        raise ValueError("No compatible pair within supplied intervals.")
    # Conservative outer box. It can include unattainable values.
    amin, amax = sqrt(max(0, lo * lo - upper)), sqrt(max(0, hi * hi - lower))
    channels = [
        (0, 0),
        (4 * lo, 4 * hi),
        (max(0, 2 * (lo - amax)), min(8, 2 * (hi - amin))),
        (2 * (lo + amin), min(8, 2 * (hi + amax))),
    ]
    lowers = []
    uppers = []
    for start, end in channels:
        pairs = list(zip(cubic_roots(start), cubic_roots(end))) + [(1, 1), (3, 3)]
        lowers.extend(min(v) for v in pairs)
        uppers.extend(max(v) for v in pairs)

    def prob(values):
        return (min(1, max(0, min(values))), max(0, min(1, max(values))))

    return [prob(p), prob(q)], list(zip(sorted(lowers), sorted(uppers)))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("inputs")
    ap.add_argument("--systematic", type=float, required=True)
    args = ap.parse_args()
    if not 0 <= args.systematic < 1:
        ap.error("Use an absolute systematic probability bound in [0,1).")
    data = {}
    with open(args.inputs, encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f):
            word = row["word"]
            if word not in WORDS[:4]:
                continue
            key = row["network"], word
            n, k = int(row["shots"]), int(row["failures"])
            if not 0 <= k <= n or n <= 0 or key in data:
                raise ValueError(row)
            radius = sqrt(log(480) / (2 * n)) + args.systematic
            data[key] = (max(0, k / n - radius), min(1, k / n + radius))
    if set(data) != {(net, w) for net in PAIRS for w in WORDS[:4]}:
        ap.error("Need eight distinct input rows.")
    print(
        "Conservative outer ranges from inputs only, ignoring correlations and some feasibility constraints."
    )
    print(
        "Intervals are padded for display. Overlap is inconclusive. The fixed compatible-unitary assumption must be tested separately."
    )
    for k in PAIRS:
        holdouts, modes = bounds([data[k, w] for w in WORDS[:4]])
        for label, (lo, hi) in zip(
            [*WORDS[4:], *[f"lambda {i}" for i in range(1, 21)]], holdouts + modes
        ):
            ceiling = min(1, hi + 1e-6) if label in WORDS[4:] else hi + 1e-6
            print(f"{k} {label}: [{max(0, lo - 1e-6):.6f}, {ceiling:.6f}]")


if __name__ == "__main__":
    main()
