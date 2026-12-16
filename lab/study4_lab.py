"""Two-loop design calculations, independent of the separate verification module.
python study4_lab.py      checks the examples and regenerates the ideal design tables
python study4_lab.py counts.csv --systematic 0.02    checks direct Bell-failure counts
Numbers generated here are theoretical. This script does not submit hardware jobs.
"""

import argparse
import csv
from pathlib import Path
from math import sqrt, log, pi
import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parent
PAIRS = {
    "finite": ((1, 1, 1, 1), (1, 1, -1, -1)),
    "dense": ((2, 1, 1, 2), (1, 2, 2, -1)),
}
WORDS = ("A", "B", "BA", "BAA", "BBA", "BABABA")
L0, C0, G = 1.0e-3, 1.0e-8, 3
EDGES = ((0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0))


def gate(q):
    # q0 I + i(qx X + qy Y + qz Z), normalized.
    u, x, y, z = q
    return np.array(
        [[u + 1j * z, y + 1j * x], [-y + 1j * x, u - 1j * z]]
    ) / np.linalg.norm(q)


def rotation(q):
    # SO(3) action of the above gate by conjugation, exact rational entries.
    a, x, y, z = q
    v = sp.Matrix([x, y, z])
    cross = sp.Matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    R = ((a * a - v.dot(v)) * sp.eye(3) + 2 * v * v.T - 2 * a * cross) / (
        a * a + v.dot(v)
    )
    assert R.T * R == sp.eye(3) and R.det() == 1
    return sp.diag(1, R)


def ideal(pair, word):
    gates = dict(zip("AB", map(gate, pair)))
    w = np.eye(2)
    for name in reversed(word):
        w = gates[name] @ w
    phi = np.array([1, 0, 0, 1]) / sqrt(2)
    return float(1 - abs(phi @ np.kron(w, np.eye(2)) @ phi) ** 2)


def check_convention(q):
    U = gate(q)
    basis = np.array(
        [np.eye(2), [[0, 1], [1, 0]], [[0, -1j], [1j, 0]], np.diag([1, -1])]
    )
    T = np.array([[np.trace(X @ U @ Y @ U.conj().T) / 2 for Y in basis] for X in basis])
    np.testing.assert_allclose(T, np.array(rotation(q), float), atol=1e-13)


def network(pair, left):
    # Build 20x20 L and a full ideal differential circuit independently of its eigenvalues.
    L = sp.zeros(20)
    components = []
    labels = [f"s{i}_{a}_{b}" for i in range(5) for a in "IXYZ" for b in "pm"]
    cap = np.zeros((40, 40))

    def add(i, j, c):
        assert c > 0
        components.append(
            (
                "C",
                labels[i],
                labels[j] if j is not None else "0",
                round(float(c) * 10, 10),
                "nF",
            )
        )
        cap[i, i] += float(c)
        if j is not None:
            cap[j, j] += float(c)
            cap[i, j] -= float(c)
            cap[j, i] -= float(c)

    for e, (i, j) in enumerate(EDGES):
        R = (
            rotation(pair[0])
            if e == 2
            else (rotation(pair[1]) if e == 5 else sp.eye(4))
        )
        w = left if e < 3 else 1
        a, b = slice(4 * i, 4 * i + 4), slice(4 * j, 4 * j + 4)
        L[a, a] += w * sp.eye(4)
        L[b, b] += w * sp.eye(4)
        L[b, a] -= w * R
        L[a, b] -= w * R.T
        for u in range(4):
            for v in range(4):
                r = w * R[u, v]
                if not r:
                    continue
                for sign in (0, 1):
                    add(
                        2 * (4 * i + v) + sign,
                        2 * (4 * j + u) + (sign ^ int(bool(r < 0))),
                        abs(r),
                    )
    for i in range(40):
        shunt = G + float(L[i // 2, i // 2]) - cap[i, i]
        add(i, None, shunt)
        components.append(("L", labels[i], "0", 1.0, "mH"))
    Q = np.kron(np.eye(20), np.array([[1.0], [-1.0]])) / sqrt(2)
    F = np.kron(np.eye(20), np.array([[1.0], [1.0]])) / sqrt(2)
    np.testing.assert_allclose(
        Q.T @ cap @ Q - G * np.eye(20), np.array(L, float), atol=1e-12
    )
    np.testing.assert_allclose(F.T @ cap @ Q, np.zeros((20, 20)), atol=1e-12)
    return L, components


def save(name, header, rows):
    with (ROOT / name).open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(header)
        writer.writerows(rows)


def make():
    modes, parts, pred, blank = [], [], [], []
    poly = []
    for k, pair in PAIRS.items():
        for q in pair:
            check_convention(q)
        x, y, z, r, h1, h2 = [ideal(pair, w) for w in WORDS]
        d = 2 * (1 - 2 * x) * (1 - 2 * z) - (1 - 2 * r) - (1 - 2 * y)
        np.testing.assert_allclose(
            [x + y, d, h1, h2],
            [1.5, 2, r + (y - x) * (3 - 4 * z), z * (3 - 4 * z) ** 2],
            atol=1e-12,
        )
        for word in WORDS:
            p = round(ideal(pair, word), 10)
            pred.append(
                [k, word, " ".join(reversed(word)), p, round(1 - 2 * p / 3, 10)]
            )
            blank.append([k, word, "", ""])
        for left in (1, 2):
            L, comp = network(pair, left)
            lam = np.linalg.eigvalsh(np.array(L, float))
            f = 1 / (2 * pi * np.sqrt(L0 * C0 * (G + lam)))
            if left == 1:
                poly.append(L.charpoly().as_expr())
                assert L.trace() == 48 and (L**3).trace() == 756
            else:
                assert (L**3).trace() == (
                    2970 if k == "finite" else sp.Rational(14724, 5)
                )
            print(
                k,
                "left",
                left,
                "T3",
                float((L**3).trace()),
                "lambda13",
                round(lam[12], 7),
                "f13 Hz",
                round(f[12], 3),
            )
            for j, (v, hz) in enumerate(zip(lam, f), 1):
                modes.append([k, left, j, round(v, 10), round(hz, 5)])
            parts += [[k, left, *c] for c in comp]
    assert poly[0] == poly[1]
    print("Both exact characteristic polynomials:", sp.factor(poly[0]))
    save(
        "predictions.csv",
        [
            "network",
            "word",
            "earliest_first",
            "ideal_bell_loss",
            "six_state_mean_survival",
        ],
        pred,
    )
    if not (ROOT / "counts_template.csv").exists():
        save("counts_template.csv", ["network", "word", "shots", "failures"], blank)
    save(
        "ideal_modes.csv",
        ["network", "left_weight", "ascending_index", "lambda", "frequency_Hz"],
        modes,
    )
    save(
        "ideal_components.csv",
        ["network", "left_weight", "type", "from", "to", "value", "unit"],
        parts,
    )
    # Demonstrate non-uniqueness of the first three losses using the matched control.
    q = PAIRS["finite"][0]
    np.testing.assert_allclose(
        [ideal((q, q), w) for w in WORDS[:4]], [0.75, 0.75, 0.75, 0], atol=1e-12
    )
    print(
        "Verified Bell holdouts, adjacency blocks, differential projection, and control."
    )


def analyze(path, systematic):
    if not 0 <= systematic < 1:
        raise ValueError("Specify a systematic probability error in [0,1).")
    observed = {}
    with open(path, encoding="utf-8-sig", newline="") as f:
        for line in csv.DictReader(f):
            key = (line["network"], line["word"])
            shots, fail = int(line["shots"]), int(line["failures"])
            if not 0 <= fail <= shots or shots <= 0 or key in observed:
                raise ValueError(line)
            observed[key] = (
                fail / shots,
                sqrt(log(2 * 12 / 0.05) / (2 * shots)) + systematic,
            )
    if set(observed) != {(k, w) for k in PAIRS for w in WORDS}:
        raise ValueError("Need the 12 distinct template rows.")
    print(
        "95% simultaneous Hoeffding bands plus provided systematic bound. No multiple re-testing."
    )
    for k, pair in PAIRS.items():
        for w in WORDS:
            p, e = observed[k, w]
            inside = abs(p - ideal(pair, w)) <= e
            print(
                f"{k:6s} {w:6s} observed {p:.5f}  [{max(0, p - e):.5f}, {min(1, p + e):.5f}]  ideal",
                "inside" if inside else "OUTSIDE",
            )
        x, y, z, r = (observed[k, w][0] for w in WORDS[:4])
        d = 2 * (1 - 2 * x) * (1 - 2 * z) - (1 - 2 * r) - (1 - 2 * y)
        e = max(observed[k, w][1] for w in WORDS[:4])
        exceptions = [0, 1, 0.5, 0.75, (5 - sqrt(5)) / 8, (5 + sqrt(5)) / 8]
        dist = max(min(abs(a - b) for b in exceptions) for a in [x, y])
        ok = d > 12 * e and max(x, y) + e < 1 and dist > e
        print(
            f"D estimate {d:.6f}. Conditional on a fixed compatible unitary pair and valid bounds, density test:",
            "passes" if ok else "inconclusive",
        )
    print(
        "Check controls, drift, leakage, device logs and model compatibility separately."
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("counts", nargs="?")
    p.add_argument(
        "--systematic",
        type=float,
        help="Worst-case probability bias per setting, established separately",
    )
    args = p.parse_args()
    if args.counts:
        if args.systematic is None:
            p.error(
                "Provide --systematic explicitly. Use 0 only for sampling-only analysis."
            )
        analyze(args.counts, args.systematic)
    else:
        make()
