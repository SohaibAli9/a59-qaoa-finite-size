<!--
LOCAL DRAFT. Nothing here has been posted.
Before using it:
  1. Publish this repository and replace every <REPO_URL> with its public URL.
  2. Tag a release and replace every <COMMIT_SHA_OR_TAG> with the full commit SHA or tag
     (optionally also archive the release on Zenodo and use its version DOI as the fixed link).
  3. Delete this comment. Issue title: "[A59]: p=1 strict inequality for q=3..20 at every n, and for every q>=3 at n>=622080q^3"
-->

### Catalogue entry

A59

### Type of contribution

Partial progress

### Result

Setting: the pure q-spin Gaussian spin glass of the entry, with all ordered tuples including repeated sites, normalization (q n^(q-1))^(-1/2), and depth-one QAOA. Write nu(1,n) = nu_{q,n}(gamma,beta) for the disorder-averaged energy density and nu_1 = V_q(gamma,beta) = -(2 gamma/q) Im[cos(2 beta) - i e^{-2 gamma^2} sin(2 beta)]^q for its thermodynamic limit.

**Theorem 1.** For every q in {3,...,20}, every integer n >= 1, and every global maximizer (gamma,beta) of nu_1 over R^2, nu(1,n) < nu_1 (strict).

**Theorem 2.** For every integer q >= 3:
- (a) the global maximizer of nu_1 is unique up to explicit symmetries, all listed;
- (b) the first correction c_1(1) is strictly negative at it;
- (c) nu(1,n) < nu_1 for every n >= 622080 q^3 and every global maximizer.

The q = 2 factor nu(1,n) = nu_1 (1 - 1/n) e^{2 gamma^2/n} is recovered independently.

How this relates to the entry: it is the p = 1 case of the conjecture. It settles q = 3..20 completely and every q >= 3 for n >= 622080 q^3. Still open are p = 1 with q >= 21 and n < 622080 q^3, and every p >= 2, including Sherrington-Kirkpatrick at p = 2. This is progress, not a full solution.

Method:
- Theorem 1 is a computer-assisted proof in exact rational interval arithmetic.
- The rest of Theorem 2 is analytic. Its numerical constants are machine-checked.
- Manuscript: `manuscript/paper.pdf` in the linked repository. Section 2 derives the finite-size formula (a short proof of eqs. (56) and (57) of arXiv:2612.19258v1 at p = 1). Section 3 covers the global optimizer, Section 4 the certificates, Section 6 c_1 and the polynomial tail.

### Fixed link to the source

<REPO_URL>/tree/<COMMIT_SHA_OR_TAG>

Primary source of the conjecture: https://arxiv.org/abs/2612.19258v1

### Lean formalization

None. The analytic arguments are written proofs. Only the numerical obligations are machine-checked (Python verifier, below).

### Verification and reproducibility

Standard library only, offline, from the repository root at <COMMIT_SHA_OR_TAG>:

```bash
OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 python3 -B checks/verify.py
```

Expected last line: `PASS: all A59 certificates, numerical proof constants, and corruption controls (...s)`. The recorded run took about 29 s with 19 MB peak memory. It checks:
- 18 optimizer brackets of width < 10^-55;
- 189 direct small-n bounds;
- 156 interval boxes covering w = 1/n in [0, 1/q] for q = 3..20;
- exp/phi enclosures against independent 500-term series through +/-50;
- every constant used in the tail proof;
- 44 brute-force Gaussian-sum replays of the closed form (q = 2..12, n = 2..5) and the ordered-tuple occupancy law;
- rejection of 1092 corrupted certificates.

Do not run it with `-O`.

Byte-identical regeneration of both certificates, about 80 s:

```bash
OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 python3 -B checks/regenerate.py
```

Expected SHA-256 hashes:
- `data/certificate.json`: `fae83f7285c66ecc008a8baa1deab8f72fb17aa7ff72b771ac823579c662fcc8`
- `data/higher_certificate.json`: `a8398121f8f57c8b7e9f6f36257ea1041100af531d6f78393e1ecc775835c23e`

Optional, uncertified 80-digit diagnostics (q = 3..40, n = 1..200, no violation found) are in `checks/diagnostic.py`. They need `mpmath` and are not proof inputs.

### AI-use statement

This work was carried out by AI agents under the supervision of Sohaib Ali, who directed it, decided what to claim, and takes responsibility for the result.
- Gemini 4 Neon surveyed the catalogue and the literature, and selected the problem.
- GPT-6.3 Astra pinned the conventions against arXiv:2612.19258v1, derived the formulas and proofs, and wrote the verification code and certificates.
- Claude Opus 5.5 ran two independent adversarial audits, and prepared the LaTeX manuscript, the release and this issue text. The audits checked the derivations by hand and with independent 80-digit computations, and their corrections are incorporated.

### Confirmation

- [ ] The linked source is public, and it has not been withdrawn by its authors.
- [ ] I agree that my contribution is published under the repository's licenses (CC BY 4.0 for content, MIT for code), and I have the right to submit it.
