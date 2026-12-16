"""Generate local OpenQASM 2.0 circuits. This never submits a job."""

from math import atan2
import numpy as np
from study4_lab import PAIRS, WORDS, ROOT, gate, ideal


def emit(path, gates, loss):
    lines = [
        "OPENQASM 2.0;",
        'include "qelib1.inc";',
        "qreg q[2];",
        "creg c[2];",
        "h q[0];",
        "cx q[0],q[1];",
        "barrier q;",
    ]
    result = np.eye(2)
    for u in gates:
        theta = 2 * atan2(abs(u[1, 0]), abs(u[0, 0]))
        phi = np.angle(u[1, 0] / u[0, 0])
        lam = np.angle(-u[0, 1] / u[0, 0])
        s, c = np.sin(theta / 2), np.cos(theta / 2)
        result = (
            np.array(
                [
                    [c, -np.exp(1j * lam) * s],
                    [np.exp(1j * phi) * s, np.exp(1j * (phi + lam)) * c],
                ]
            )
            @ result
        )
        lines.extend([f"u3({theta:.16f},{phi:.16f},{lam:.16f}) q[0];", "barrier q;"])
    np.testing.assert_allclose(1 - abs(np.trace(result) / 2) ** 2, loss, atol=1e-12)
    lines.extend(["cx q[0],q[1];", "h q[0];", "measure q -> c;"])
    path.write_text("\n".join(lines) + "\n", encoding="ascii")


def main():
    out = ROOT / "circuits"
    out.mkdir(exist_ok=True)
    for k, pair in PAIRS.items():
        g = dict(zip("AB", map(gate, pair)))
        for word in WORDS:
            emit(
                out / f"{k}_{word}.qasm",
                [g[w] for w in reversed(word)],
                ideal(pair, word),
            )
        for n in (2, 4, 6):
            seq = [g[w] for w in ("ABA"[: n // 2])]
            emit(
                out / f"control_{k}_echo{n}.qasm",
                seq + [u.conj().T for u in reversed(seq)],
                0.0,
            )
    emit(out / "control_identity.qasm", [], 0.0)
    q = PAIRS["finite"][0]
    for word in WORDS[:4]:
        emit(
            out / f"control_parallel_{word}.qasm",
            [gate(q)] * len(word),
            ideal((q, q), word),
        )
    print("Wrote circuits to", out)


if __name__ == "__main__":
    main()
