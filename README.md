# The sharp quantum Fisher information bound for PPT states

This repository presents an AI-assisted, computer-assisted proof of Conjecture 1 in [Pál, Tóth, Bene, and Vértesi, *Physical Review Research* 3, 023101 (2021)](https://doi.org/10.1103/PhysRevResearch.3.023101).

For every integer $d\ge 2$, every positive-partial-transpose density operator $\rho$ on $\mathbb{C}^{2d}\otimes\mathbb{C}^{2d}$, and the Hamiltonian $H$ in Eq. (3) of the original paper,

$$
F_Q(\rho,H) \le \frac{16\sqrt d}{1+\sqrt d}.
$$

The original paper supplies attaining states. The proof derives row and column constraints from positivity under partial transpose and reduces the bound to a weighted matrix-norm inequality. It proves $d=2$ and $d\ge64$ analytically and covers every dimension $3\le d\le63$ with exact rational certificates.

- [Proof manuscript (PDF)](qfi_conjecture_proof.pdf)
- [LaTeX source](qfi_conjecture_proof.tex)

## Reproduce the finite certificates

Run these commands in the repository root with Python 3.8 or later. Both certificates use the Python standard library.

```bash
python -B verify_qfi_reduced_norm_d3.py
python -B verify_qfi_reduced_norm.py
```

The first program verifies $d=3$ using 41 exact boxes. The second verifies each integer dimension from $4$ through $63$. The interval-coverage arguments and inequalities checked by the scripts are given in Section 5 of the manuscript.

## Review status

This manuscript is available for independent scrutiny. AI tools helped develop the proof and verify its steps. The manuscript is unrefereed.
