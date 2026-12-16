"""Optional cross-check. Run with Qiskit 2.x, no backend or account required."""

from pathlib import Path
import csv
import qiskit
from qiskit import qasm2
from qiskit.quantum_info import Statevector

root = Path(__file__).resolve().parent
with (root / "predictions.csv").open(encoding="utf-8") as f:
    targets = {
        row["network"] + "_" + row["word"]: float(row["ideal_bell_loss"])
        for row in csv.DictReader(f)
    }
targets.update(
    {
        "control_parallel_" + w: x
        for w, x in zip(["A", "B", "BA", "BAA"], [0.75, 0.75, 0.75, 0])
    }
)
targets.update(
    {
        "control_" + k + "_echo" + str(n): 0
        for k in ("finite", "dense")
        for n in (2, 4, 6)
    }
)
targets["control_identity"] = 0
for name, p in targets.items():
    circuit = qasm2.load(str(root / "circuits" / (name + ".qasm")))
    ideal = Statevector.from_instruction(
        circuit.remove_final_measurements(inplace=False)
    )
    p_fail = 1 - ideal.probabilities()[0]
    assert abs(p_fail - p) < 1e-10, (name, p, p_fail)
print(
    "Qiskit",
    qiskit.__version__,
    len(targets),
    "OpenQASM circuits passed independent ideal statevector checks.",
)
