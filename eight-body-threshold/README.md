# The first fold of twenty families of eight-body central configurations

**Computer-assisted research draft for independent review · 16 December 2026**

The minimum peak mass contrast that can cause a singularity along a continuation from the twenty listed shapes is approximately **0.62095532493%**. The only critical mass pattern at that budget has three equal heavier bodies and five equal lighter bodies. This covers all independent variations of the eight masses, including changes of direction along a path. Disconnected components that never meet these starting configurations are outside the theorem.

- [Illustrated manuscript](optimum/paper/output/pdf/threshold.pdf)
- [Proof map and exact computational statements](optimum/PROOF.md)
- [Threshold and connected components](optimum/topology/ARGUMENT.md)
- [The fold surfaces above threshold](optimum/test_audit/GEOMETRY.md)
- [Volume bounds for independent uniform targets](optimum/topology/VOLUME.md)

## Reproduce

Use an extracted copy. The test environment was Apple Silicon macOS, CPython 3.9.6, NumPy 2.0.2 and python-flint 0.6.0. A matching Python environment with these dependencies is sufficient. The scripts need no original census inputs, Rust, network access or local configuration. Leave assertions enabled.

    python -B optimum/replay.py

Add **--audit** for the higher precision pass, directional series, remaining eighteen families' alternate derivatives and window checks. The runner checks the SHA-256 manifest before and after execution. It reruns the calculations and prints the results. A failed check is inconclusive. The computations depend on reliable interval arithmetic. Different versions may propose other bases or subdivisions. Internally recorded logs are evidence of earlier runs.

To isolate the threshold proof alone use **python -B optimum/certify.py**. A run with **--pair-only** covers just the two exceptional shapes. The probability statement additionally requires **python -B optimum/volume.py**. The raw targets are independent uniform masses between 0.9969 and 1.0031. Each moves on a straight segment from one. The event is that some labeling of a listed start reaches a fold on the segment. The probability bounds refer solely to this sampling law.

## Contents and provenance

The supporting files under fold and nearby contain the local root and interval routines used by the main checker. Their optional entry points for older experiments are outside this package's replay. The integer hints specify the twenty starting geometries in row order, with coordinates in units of one ten-millionth. See [OpenRSI issue 37](https://github.com/OpenRSI-Foundation/physics-commons/issues/37) and the [coordinate source](https://github.com/radiatus-generis/physics-commons-problem-34/blob/main/submission/ccs.json) for the earlier witnesses. The source file used for cross-checking had SHA-256 47c62db947fca6f65e5415ec839a2dd34d2f8e47fa6c523cb0e225a5254a29be. No external upper bound enters this calculation.

[Van Outryve's equal-mass preprint](https://github.com/Neverbornex/eight-body-minimum-width) treats a different completeness question. This draft addresses singularities in the components through the stated witnesses. No external peer review, priority determination or site verdict has been obtained.

To rebuild the document in a separate working copy, enter optimum/paper and run **tectonic --outdir output/pdf threshold.tex**. Both vector figures are included. Regenerate the illustrative data with sample.py in the proof environment and the charts with charts.py in an environment with ReportLab. The checker never consumes the illustrations. Regenerated outputs may change file hashes.

OpenAI Codex produced the calculations, internal cross-checks and manuscript as a research draft. The main research question and direction were chosen with the user. No claim of independent human verification is made.
