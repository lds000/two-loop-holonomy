# Proposed tests of two-loop holonomy

This supplement accompanies [the preprint](../paper/two-loop-holonomy.pdf). All values are ideal calculations. No hardware jobs were submitted. Words act rightmost first. The files call the order-12 design finite and use the dense design at x = 3/5 with positive axis overlap.

## Reproduce locally

The files in circuits/ and the CSV tables are ready to inspect. For a fresh Windows environment with Python 3.11, use PowerShell in this folder.

    python -m venv .venv
    .\.venv\Scripts\python.exe -m pip install numpy==2.2.6 sympy==1.14.0 qiskit==2.6.3
    .\.venv\Scripts\python.exe study4_lab.py
    .\.venv\Scripts\python.exe check_components.py
    .\.venv\Scripts\python.exe make_circuits.py
    .\.venv\Scripts\python.exe check_qasm.py

Qiskit is optional for all steps except the final independent simulation. The design scripts regenerate predictions, component lists and circuits. Keep measured data in separate files. The exact polynomial check uses rational rotation matrices, with no import from the original project.

## Two-qubit pilot

1. Pick a connected qubit pair and record the device, calibration time, physical mapping, compilation settings, native instructions and raw results. Use the 12 main OpenQASM 2.0 files beginning with finite_ or dense_. The file suffix is the matrix word. The file already puts gates in chronological order. For example, BBA applies A first. Keep barriers and inspect the compiled sequence. Freeze the implementation of each primitive before running the words. Never replace a word by its single equivalent matrix.
2. Plan 4,000 shots per main setting, split into randomized interleaved blocks. Budget controls separately. The 11 control files comprise one empty Bell round trip, six inverse echoes of length 2, 4 or 6, and four parallel-axis tests. All echoes and the identity ideally return 00. The parallel gates set B equal to the finite A. Losses for A, B, BA and BAA are 75%, 75%, 75%, 0%. Verify preparation, measurement, coherent error, leakage, drift and near-unitarity independently. Echoes cannot certify these alone.
3. Count 00 as success and all other two-bit outcomes as failures. Record losses, discarded trials and invalid shots separately. Do not postselect a favorable subset. Keep the two BBA and two BABABA outputs hidden until the prediction file is frozen. Copy counts_template.csv to inputs.csv and fill only A, B, BA, BAA for each design. These commands use the activated environment's Python. The example 0.02 is a hypothetical absolute error bound, not a measured device value. Replace it with a justified bound or use 0 for sampling-only exploration.

       python predict_from_counts.py inputs.csv --systematic 0.02 > frozen_predictions.txt

4. Archive the file before opening the held-out measurements. Add all settings to a new counts.csv and run the check below.

       python study4_lab.py counts.csv --systematic 0.02

5. Compare the held-out bands with the frozen ranges. Disjoint bands challenge the model or the error budget. Overlap alone cannot prove agreement. Compare all baseline modes to the independently measured laboratory spectrum with its own simultaneous error budget. The two scripts use the same family of 12 simultaneous intervals. The reported 95% sampling coverage is conditional on fixed independent trials. The sampling bound excludes the controls and calibration uncertainty. Use an allocated risk budget for any joint claim covering additional measurements.
6. The frozen ranges bound the held-out polynomials on the input box using endpoints and, for the cubic, its stationary points. The mode bounds use monotonic root branches and sorted endpoint lists. These are deliberately conservative. They allow some nonphysical combinations, so they can be wider than the true feasible set. They do not certify that all measurements describe a single compatible unitary pair. Density is conditional on that premise.

For a one-qubit alternative, prepare each of the six Pauli eigenstates, apply the word and measure whether the same state returns. With equal weighting and no leakage, the mean survival F gives P = 1.5(1 − F). Use the survival column of predictions.csv. Do not feed those counts to the Bell-count script. Its probability bounds assume direct binary Bell failures.

## Passive spectrum design

Filter ideal_components.csv by exactly one network and left_weight. Each row describes one ideal component, with endpoint 0 meaning ground. A label such as s2_X_m means the minus rail of the X coordinate at site 2. Every design uses 40 grounded inductors. Each finite configuration uses 88 capacitors and each dense configuration 96, including shunts. Reconfigure the shunts as well as the links after changing weights. The graph has no direct electrical connection to the qubit device.

The table uses ideal values. Assess tolerance, inductor series resistance, parasitic capacitance, instrument loading, ground coupling and common-mode suppression before committing to a board. Start with a SPICE model and measured parts. Independently characterize C and L, including their frequency dependence. Use differential drives and high-impedance differential readout. Measure responses across the whole band, including the lower resonances after doubling. For each drive record all port phasors and the actual injected currents. Fit a reciprocal multiport model using independent drives and several frequencies. In the ideal differential basis Y = iωC + (iωL₀)⁻¹I. Pure peak counting loses repeated modes. Do not insert the target eigenvalues in a fitting model.

check_components.py reads the exported parts lists back, builds the 40-node matrices, checks common-mode decoupling and compares all differential frequencies with ideal_modes.csv. The table is sorted by ascending dimensionless eigenvalue, hence descending frequency. The preselected index 13 counts multiplicities from one. The intended observation concerns an engineered matrix. It would give no evidence for the masses of elementary particles.
