# Depth-one QAOA on pure spin glasses: finite-size bounds for q = 3..20 and a polynomial tail for every q >= 3

This repository contains a manuscript and a computer-assisted proof for entry **A59** of [Open Quantum Problems](https://github.com/jpbruneton/open_quantum_problems), "Finite-size QAOA on spin glasses never beats its thermodynamic limit". The conjecture is due to Khan, Boulebnane, Larson and Shaydulin, [arXiv:2612.19258v1](https://arxiv.org/abs/2612.19258v1). The result is **partial progress**, which corresponds to the catalogue status *Improved*. It is **not a full resolution**: depth p = 1 with q >= 21 and n < 622080 q^3 is still open, and so is every depth p >= 2.

## Setting

Take the pure q-spin Gaussian spin glass over all ordered tuples, repeated sites included:

    C_n(sigma) = (q n^(q-1))^(-1/2) * sum_{I in [n]^q} J_I prod_{i in I} sigma_i,   J_I iid N(0,1).

Let `nu_{q,n}(gamma, beta)` be the disorder-averaged energy per spin of depth-one QAOA, `e^{-i beta B} e^{-i gamma C_n} |+>^n` with `B = sum_i X_i`. Larger is better. Its thermodynamic limit is

    V_q(gamma, beta) = -(2 gamma / q) Im[cos(2 beta) - i e^{-2 gamma^2} sin(2 beta)]^q.

## Results

**Theorem 1 (all finite sizes, eighteen spin orders).** For every q in {3, ..., 20}, every integer n >= 1, and every global maximizer (gamma, beta) of V_q over R^2:

    nu_{q,n}(gamma, beta) < V_q(gamma, beta).

**Theorem 2 (every spin order).** For every integer q >= 3:

1. V_q has a unique positive principal global maximizer. Its symmetry equivalents are listed exactly in Section 3 of the manuscript.
2. The first finite-size correction c_1 in `nu_{q,n} = V_q + c_1/n + O(1/n^2)` is strictly negative at that maximizer.
3. For every integer n >= 622080 q^3 and every global maximizer, `nu_{q,n} < V_q`.

For q = 2 the known factor `nu_{2,n} = V_2 (1 - 1/n) e^{2 gamma^2/n}` is recovered independently.

**How the proofs work.**
- Theorem 1 is computer-assisted. Exact rational interval arithmetic (320-bit outward rounding, standard library only) certifies, for each q, a bracket of width below 10^-55 around the optimizer. It then certifies strict positivity of the energy gap at every n < q, and of the gap divided by w on a contiguous box cover of w = 1/n in [0, 1/q].
- The optimizer classification, the sign of c_1 and the polynomial tail in Theorem 2 are written analytic proofs. Every numerical constant they use is checked by machine.

## Public files

- [`manuscript/paper.tex`](manuscript/paper.tex): canonical LaTeX source.
- [`manuscript/paper.pdf`](manuscript/paper.pdf): compiled manuscript, 13 pages.
- [`manuscript/note.md`](manuscript/note.md): plain-text companion with the same mathematics.
- [`checks/verify.py`](checks/verify.py): one-command offline verifier. It runs everything listed below.
- [`checks/rational.py`](checks/rational.py): outward-rounded rational intervals, with `exp` and `phi(x) = (e^x - 1)/x`.
- [`checks/kernel_checks.py`](checks/kernel_checks.py): independent 500-term series checks of `exp`/`phi` through +/-50, plus every constant used in the polynomial-tail proof.
- [`checks/replay.py`](checks/replay.py): compares a brute-force Gaussian configuration sum with the closed form for q = 2..12 and n = 2..5 (44 cases), and checks the ordered-tuple occupancy law by multinomial counting and by tuple enumeration.
- [`checks/certify.py`](checks/certify.py), [`checks/higher.py`](checks/higher.py), [`checks/angles.py`](checks/angles.py), [`checks/centered.py`](checks/centered.py): certificate verifiers and generators for q = 3, 4 and for q = 5..20.
- [`checks/corruptions.py`](checks/corruptions.py): 1092 malicious-certificate controls, all of which must be rejected.
- [`checks/regenerate.py`](checks/regenerate.py): regenerates both certificates and requires byte-identical output.
- [`checks/CONVENTIONS.md`](checks/CONVENTIONS.md): pinned normalization and formulas.
- [`data/certificate.json`](data/certificate.json), [`data/higher_certificate.json`](data/higher_certificate.json): exact rational input certificates.
- [`data/verification.log`](data/verification.log): output of the recorded verifier run.
- [`data/provenance.json`](data/provenance.json): source citation and SHA-256 hashes of the arXiv snapshots that were read.
- [`checks/diagnostic.py`](checks/diagnostic.py), [`checks/scaling_diagnostic.py`](checks/scaling_diagnostic.py), [`data/diagnostic_summary.json`](data/diagnostic_summary.json), [`data/scaling_diagnostic.json`](data/scaling_diagnostic.json): optional 80-digit `mpmath` diagnostics. These are **not proof inputs** and are kept separate from verification.

## Reproduce

From the repository root, with Python 3.10 or later and the standard library only, offline:

```bash
OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 python3 -B checks/verify.py
```

The last line should be `PASS: all A59 certificates, numerical proof constants, and corruption controls (...s)`. The recorded run took 28.9 s with 19 MB peak memory and covered:
- 18 optimizer brackets;
- 189 small-n direct bounds;
- 156 interval boxes;
- 44 Gaussian-sum replays;
- the proof constants;
- 1092 rejected corruptions.

Never run the checks with `python3 -O`, which strips assertions. `rational.py` refuses to load under `-O`.

To regenerate both certificates and confirm they are byte-identical (about 80 s):

```bash
OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 python3 -B checks/regenerate.py
```

The expected SHA-256 hashes are `fae83f7285c66ecc008a8baa1deab8f72fb17aa7ff72b771ac823579c662fcc8` for `certificate.json` and `a8398121f8f57c8b7e9f6f36257ea1041100af531d6f78393e1ecc775835c23e` for `higher_certificate.json`.

The optional diagnostics need `mpmath`:

```bash
python3 -B checks/diagnostic.py
python3 -B checks/scaling_diagnostic.py
```

To rebuild the PDF:

```bash
cd manuscript && pdflatex paper.tex && pdflatex paper.tex
```

## Scope

- **Proved analytically.**
  - The finite-size closed form: the ordered-tuple occupancy recurrence (Lemma 2.1) and the Gaussian disorder average (Lemma 2.2, which is the p = 1 case of eqs. (56) and (57) of Khan et al.).
  - The global optimizer classification for every q >= 3.
  - c_1 < 0 for every q >= 3.
  - The polynomial tail n >= 622080 q^3 for every q >= 3.
- **Checked computationally, in exact rational interval arithmetic.**
  - The optimizer brackets and all-n gap certificates behind Theorem 1 for q = 3..20.
  - Every numerical constant in the tail proof.
  - Replays that corroborate the closed form for q = 2..12.
- **Not established.**
  - The cases q >= 21 with n < 622080 q^3.
  - Any depth p >= 2.
  - Mixed spin glasses.
  - The scale heuristics in Section 7.1 of the manuscript are labelled sketches and are not used in any proof.
  - The 80-digit diagnostics (q = 3..40, n = 1..200, no violation found) are uncertified evidence only.
- **Formalization.** There is none. The analytic arguments are written proofs, not Lean objects.
- **Priority.** As of 17 December 2026 we know of no earlier proof of these statements. The conjecture was posed on 11 December 2026.

## AI-use statement

This work was carried out by AI agents under the supervision of Sohaib Ali. He directed the work, decided what to claim, and takes responsibility for the result.

- **Gemini 4 Neon** surveyed the catalogue and the literature, and selected the problem.
- **GPT-6.3 Astra** pinned the conventions against the primary source, derived the formulas and proofs, and wrote the verification code and certificates.
- **Claude Opus 5.5** ran two independent adversarial audits and prepared the LaTeX manuscript and this release. The audits checked every derivation by hand and with independent 80-digit computations, and their corrections are incorporated here.

AI use is not evidence for or against correctness. The argument should be checked on its own terms, and the numerical obligations by rerunning the verifier.

## License

Code (`checks/`) is under the [MIT License](LICENSE). The manuscript, data and documentation are under [CC BY 4.0](LICENSE-CONTENT). See [`CITATION.cff`](CITATION.cff) for how to cite this repository.
