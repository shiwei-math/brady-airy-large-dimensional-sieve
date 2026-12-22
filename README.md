# Universal Airy Critical Law for Large-Dimensional Sieves, Extremal Finite Tables, and Exponential-Sum Cutoffs

**Resolving Brady's Conjecture 1**

Shiwei Chen, Nanjing Tech University, Nanjing 211816, China

[0009-0001-2523-700X](https://orcid.org/0009-0001-2523-700X) |
[zabc@njtech.edu.cn](mailto:zabc@njtech.edu.cn) | December 22, 2026

[Read the paper](main.pdf) | [LaTeX source](main.tex) | [Exact certificates](verify_certificates.py) | [Citation](CITATION.cff) | [Zenodo DOI 10.5281/zenodo.25515415](https://doi.org/10.5281/zenodo.25515415)

Set $L_\kappa=(\kappa/3)^{1/3}$. In the transition region
$(s_\kappa-2\kappa)/L_\kappa\to t$, the two optimal sifting functions
tend to $1-A(t)$ and $1+A(t)$. The last point $t_*$ of the plateau
$A(t)=1$ is strictly negative. Thus

$$
\beta_\kappa=2\kappa+t_* L_\kappa+o(L_\kappa).
$$

This proves [Brady's Conjecture 1](https://notzeb.com/phd-thesis.pdf#page=10).
The two curves use [Chapter 6, (6.1)](https://notzeb.com/phd-thesis.pdf#page=87):
individual remainders $|A_d-yg(d)|\le K(d)$, first $z\to\infty$ at fixed
$\kappa,K,s$, then $\kappa\to\infty$. Under
[Ford's unit-coefficient convention](https://ford126.web.illinois.edu/sieve2023.pdf#page=37),
the expansion describes the **asymptotic positivity threshold** for
$z\ge z(\kappa,B,t)$. It does not give uniformity for small $z$ or the
two curves in that convention.

## Reading the proofs

- **Part I, Sections 1-3.** The Airy variational problem, the Fourier
  constraint for a single word, and exact signed realizations. The
  strict one-sided margin in Theorem 1.1 permits exact finite deletion.
- **Part II, Sections 4-5.** Theorems 4.1 and 4.2 distinguish the sieve
  conventions. Theorem 5.1 uses the continuous result directly to
  determine the cutoff for positive rates and conjugation-closed lists
  in fixed sectors $|\arg\lambda|\le\theta<\pi/6$.
- **Part III, Sections 6-10.** The logarithmic law, exterior saddle,
  and unrestricted relative tail. Section 9 recovers the empty word
  by a damped two-variable contour shift. Section 10 transfers the
  relative estimates through factorial moments on fixed prime bands.

For $q=s_\kappa-2\kappa$, $q/\kappa^{1/3}\to\infty$ and
$q/\sqrt\kappa\to0$, Theorem 10.1 gives

$$
1-f_\kappa(s_\kappa)\sim F_\kappa(s_\kappa)-1
\sim \tfrac12\exp\left(-2q^{3/2}/\sqrt{3\kappa}\right).
$$

The logarithmic law extends to $q/\kappa\to0$. The relative leading
term when $q/\sqrt\kappa\to c>0$ remains open.

## Reproduce the finite checks

Use Python 3 with SymPy (tested with Python 3.14 and SymPy 1.14.0).
From the repository root:

```sh
python -B verify_certificates.py
```

The verifier uses integer, rational and symbolic arithmetic. It checks
contour and phase identities, polynomial interpolation and signs, exact
cylinder cancellations, mixed squares, deletion, conditional Poisson
moments, Bonferroni bounds and arithmetic weights. It also checks
conditional squares at budget ties, the moving truncation identity and
the residue sign on both sides of the crossing. The analytic limits are
proved in the manuscript.

| Command | Exit | Meaning |
| --- | ---: | --- |
| `python -B verify_certificates.py` | 0 | All finite checks pass. |
| `python -O verify_certificates.py` | 1 | Assertions are disabled; verification is refused. |
| `python -B verify_certificates.py --mutate` | 1 | Reversing the residue sign breaks the horizontal integral identity. |
| `python -B verify_certificates.py --unknown` | 2 | Unsupported argument. |

## Build and integrity

To build separately from the distributed PDF, create a directory named
`build` and run:

```sh
tectonic -X compile --keep-logs --outdir build main.tex
```

[SHA256SUMS.txt](SHA256SUMS.txt) covers the seven distributed files other
than the manifest itself. To check the original files with GNU coreutils,
run `sha256sum -c SHA256SUMS.txt` before replacing the PDF. Rebuilds may
differ in timestamps or TeX resources.

Released under the [MIT License](LICENSE).
