# The first fold in twenty families of planar eight-body central configurations

**Research draft · 16 December 2026 · Awaiting independent review**

[Read the paper (10 pages)](eight-body-threshold/optimum/paper/output/pdf/threshold.pdf) · [Download the verification package](https://github.com/brownjasonlee/eight-body-first-fold/releases/download/v1.0-review/Eight-body-fold-review.zip) · [Proof map](eight-body-threshold/optimum/PROOF.md)

How little can the masses change before two rigidly rotating arrangements of eight point masses meet?

We start with twenty specified equal-mass configurations in the plane. Along each continuous path of central configurations, we record the largest value of the heaviest mass divided by the lightest, minus one. We minimize this peak contrast over all the listed starts, labelings and paths that reach a singularity. All eight masses can vary independently.

## Proposed result

The first encounter occurs when three equal heavier bodies each outweigh the other five by **approximately 0.6209553%**. Shapes 9 and 14 meet at an ordinary fold. The calculation places the minimum peak contrast strictly between `0.006209553249300094054` and `0.006209553249300094055`.

The claim concerns connected components that meet the [twenty listed starts](eight-body-threshold/fold/hints.json). It does not require a complete census at equal masses. It leaves unrelated components open. This is a question about equilibria as parameters change, with no claim about the time evolution of a physical system.

## Reproduce the calculation

The [review release](https://github.com/brownjasonlee/eight-body-first-fold/releases/tag/v1.0-review) includes the PDF, a ZIP of the verification directory and SHA-256 checksums. The same directory appears here. From the root of a clone or the directory containing the extracted folder, run the following in a fresh Python environment.

```sh
cd eight-body-threshold
python -m pip install -r requirements.txt
python -B optimum/replay.py --audit
```

The test environment used CPython 3.9.6 on Apple Silicon, NumPy 2.0.2 and python-flint 0.6.0. Keep assertions enabled. After dependency installation the checks run offline. The runner checks the 38-file manifest before and after the six calculations. [Detailed instructions and provenance](eight-body-threshold/README.md) describe the shorter checks.

A pass reproduces the computational inequalities. The mathematical arguments connecting those inequalities to the result still need independent review. The alternate derivative implementations share the same interval arithmetic library. There is no formal proof-assistant verdict.

## Where scrutiny helps

1. **Joining local solutions.** Does the common equal-mass contact establish agreement across each shared face? See [the continuation argument](eight-body-threshold/optimum/topology/ARGUMENT.md) and pages 4 and 7–9.
2. **Counting components.** After identifying rotations, reflections and simultaneous relabelings, does the argument at the fold justify the change from twenty components to nineteen? See page 4.
3. **Sampling.** Does the [volume calculation](eight-body-threshold/optimum/topology/VOLUME.md) count each target once over all labelings? The probability applies only to the specified independent uniform sampling law.

[Issues](https://github.com/brownjasonlee/eight-body-first-fold/issues) are welcome for errors, independent checks and earlier references. Please include the page or file, release version and any reproduction details.

## Provenance

The starting witnesses come from the [OpenRSI discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/37) and [public coordinates](https://github.com/radiatus-generis/physics-commons-problem-34/blob/main/submission/ccs.json). Page 10 discusses related bifurcation results and the proposed equal-mass census. Priority remains open.

OpenAI Codex assisted with the mathematical arguments, code, internal checks and writing. This is an invitation to scrutinize the result. No endorsement or independent expert verification is implied.
