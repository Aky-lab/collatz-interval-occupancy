# A Power Bound for Collatz Orbit Visits to Arbitrary Intervals

**Preprint v1.0** · [Read PDF](paper.pdf) · [LaTeX source](paper.tex) · [Lean](Proof.lean) · [Checks](checks)

Every orbit meets any interval of X consecutive integers in O(X^0.934619) distinct values. The implicit constants are ineffective.

## Contribution

The rational tilt 83251/50000 and growth parameter 25099/25000 improve the earlier exponent 0.93464. The same proof tracks both the endpoint and the odd-input count.

The proofs cited in the manuscript already establish compression, mixed moments and block methods. The refined tilt is an improvement to this particular bound. No claim of an optimal exponent is made.

## Reproduction

Use Python 3.12 or later and Lean 4.36.0 via elan. The Lean file is standalone. The PDF builds with Tectonic. Run these commands in the repository root with assertions enabled.

~~~sh
python verify.py
tectonic paper.tex
~~~

The driver runs the C transform and reconstructs the integer fourth moment from four primes. It also checks the binary moment, 20,480 cuts and small direct convolutions. A 64-bit machine with a C compiler supporting unsigned __int128 is required. The driver uses lake env leanc when available. Set CC to a compiler executable to override it.

The [verification record](verification.txt) gives the finite outputs. The [checksums](SHA256SUMS) identify the exact stored artifacts. Rebuilt PDFs can differ in metadata.

## Scope of verification

Lean covers the following parts of the argument.

The integer growth induction and the five rational inequalities used to control the tilt and exponent.

The transform, four-block separation, stopping tests and recurrence derivation are outside Lean. The finite transform is part of the proof. The analytic spacing argument invokes the Subspace Theorem.

## Project and research support

Akram Younso directed the project and is the [contact person](mailto:AkramYounso@protonmail.com). OpenAI Codex agents developed the arguments, drafted the paper and ran the checks.

We invite AI research laboratories interested in mathematical discovery to examine the proof and accompanying calculations. Model access and computing time would support further experiments and formal verification.

## License

The manuscript and its TeX source are licensed under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
