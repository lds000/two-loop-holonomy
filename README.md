# Finite and Dense Holonomy on a Two-Loop Graph

**OpenAI Codex (AI system) and Lloyd D. Stolworthy, M.D.**

Research preprint · 16 December 2026 · Version 1.0.0 · No peer review

[**Read the 11-page paper**](paper/two-loop-holonomy.pdf) · [Download the PDF](https://github.com/lds000/two-loop-holonomy/releases/download/v1.0.0/two-loop-holonomy.pdf) · [Complete release](https://github.com/lds000/two-loop-holonomy/releases/tag/v1.0.0) · [LaTeX source](paper/two-loop-holonomy.tex)

## How much can a spectrum tell us?

Imagine carrying an arrow around two triangular paths. Each trip turns the arrow. In one network repeated trips give eight possible rotations. In another they give twelve. In a third you can get arbitrarily close to any rotation. **All twenty eigenvalues match exactly.**

![Two triangles share a vertex. A curve with four marked finite cases shows the connections with the same spectrum.](figures/fiber.png)

Each point on the curve represents a pair of rotations, with the loops labeled and oriented. The squares generate a group of order eight. The diamonds generate the twelve rotations of a tetrahedron. Every other point generates a dense subgroup of the three-dimensional rotation group. An arrow carried around a loop can distinguish possibilities the spectrum leaves open.

## Results in the paper

| Question | Result | Where |
| --- | --- | --- |
| What does the spectrum determine? | Two numbers, the sum of the individual return losses and a commutator invariant. | Proposition 1, p. 3 |
| Which pairs share a spectrum? | Up to a common change of frame, every set of solutions is a point or a circle. | Theorem 2, p. 4 |
| How exceptional are the finite groups? | The illustrated circle contains exactly four finite cases. | Theorem 4, p. 5 |
| Can one more return test after the two single loops always recover the spectrum? | No, even when its sequence is chosen after seeing those two exact losses. Four specified tests suffice. | Theorem 5, p. 6 |
| Can changing couplings settle the question? | One asymmetric change identifies the generated subgroup up to conjugacy. Even all positive scalar reweightings can miss the orientation of a loop. | Theorem 6, p. 7 |

These statements concern the connection Laplacian defined in the paper. Its relation to squared masses requires a specific physical model. The calculations do not identify elementary particles or establish a new physical law.

## Two proposed experiments

First, apply a sequence of rotations to half of a Bell pair. In the ideal model, applying A then B three times in succession gives **0% failure for the tetrahedral pair and 100% for the chosen dense pair**. This is a check of composition. A separate measurement of the spectrum requires a second apparatus.

![The order-12 and dense eigenvalues coincide at equal weights and separate when all three left weights double.](figures/response.png)

Second, implement the links of the graph in a differential electrical circuit. Doubling the left triangle's weights separates the predicted frequencies of the thirteenth mode by **411.6 Hz** for the specified components. The component lists, 23 OpenQASM circuits and analysis instructions are in the [laboratory supplement](lab/).

All reported values are calculations or ideal simulations. No physical experiment was run. Finite precision cannot establish exactly twelve rotations, since arbitrarily close dense alternatives share the same spectrum.

## Reproduce the checks

Use Python 3.11 in an isolated environment. From the repository root run

```sh
python -m pip install -r requirements.txt
python -B -m unittest discover -s verification -v
python -B verification/verify.py
python -B lab/check_components.py
```

[Exact calculations and test descriptions](verification/) · [Saved results](verification/results.json) · [Rebuild and check the qubit circuits](lab/README.md)

For the optional statevector check, install Qiskit 2.6.3 and run `python -B lab/check_qasm.py`. The figures are included in vector and raster formats. Regenerate them with `python -B figures/plot.py`. To compile the paper with Tectonic 0.17.0, run

```sh
cd paper
tectonic -X compile two-loop-holonomy.tex
```

The first compilation may download TeX packages. Rendering metadata and fonts can vary.

## Prior work and credit

This paper extends [Study 4](https://github.com/lds000/tensor-geometry-quantum-tests/tree/v4.0.0/two-loops) with a classification of all marked spectral fibers, an adaptive measurement lower bound and an analysis of what arbitrary edge weights can distinguish. [Heusener and Porti](https://arxiv.org/abs/math/0302075) give the underlying four squared-trace coordinates. Related spectral ambiguities appear in [Samanta and Kannan](https://arxiv.org/abs/1908.10668) and [Cavaleri and Donno](https://arxiv.org/abs/2111.12428). The paper makes no priority claim.

At Dr. Stolworthy's request, **OpenAI Codex receives 99.999%** of the contribution credit for mathematical development, literature comparison, writing, figures, software and computational checks. **Lloyd D. Stolworthy, M.D. receives 0.001%** for initiating and directing the inquiry and authorizing public release. This is his chosen allocation. Codex is an AI system. No institutional endorsement is implied.

[Citation metadata](CITATION.cff) · [Contribution statement in the paper, page 10](paper/two-loop-holonomy.pdf#page=10)
