"""Audit the component list independently and estimate ideal matching requirements."""

from pathlib import Path
import csv
import numpy as np

ROOT = Path(__file__).resolve().parent


def read(name):
    with (ROOT / name).open(encoding="utf8") as f:
        return list(csv.DictReader(f))


parts = read("ideal_components.csv")
modes = read("ideal_modes.csv")
for design in ["finite", "dense"]:
    for left in ("1", "2"):

        def select(rows):
            return [
                r for r in rows if (r["network"], r["left_weight"]) == (design, left)
            ]

        circuit = select(parts)
        target = select(modes)
        rails = sorted({r["from"] for r in circuit if r["type"] == "L"})
        assert len(rails) == 40 and len(target) == 20
        cap = np.zeros((40, 40))
        ind = np.zeros(40)
        for r in circuit:
            i = rails.index(r["from"])
            if r["type"] == "L":
                assert r["to"] == "0" and r["unit"] == "mH"
                ind[i] = float(r["value"]) * 1e-3
            else:
                assert r["type"] == "C" and r["unit"] == "nF" and float(r["value"]) > 0
                u = np.eye(40)[i]
                if r["to"] != "0":
                    u -= np.eye(40)[rails.index(r["to"])]
                cap += float(r["value"]) * 1e-9 * np.outer(u, u)
        assert np.all(ind > 0)
        v = np.diag(np.sqrt(ind))
        T = v @ cap @ v
        # Sorted rails within each coordinate are m, p.
        minus = np.kron(np.eye(20), np.array([[-1.0], [1.0]])) / np.sqrt(2)
        plus = np.abs(minus)
        assert np.linalg.norm(plus.T @ T @ minus) < 1e-22
        freqs = 1 / (2 * np.pi * np.sqrt(np.linalg.eigvalsh(minus.T @ T @ minus)))
        expected = np.array([float(r["frequency_Hz"]) for r in target])
        print(
            design,
            left,
            len(circuit),
            "components, max error Hz",
            max(abs(freqs - expected)),
        )
        np.testing.assert_allclose(freqs, expected, rtol=0, atol=1e-5)
