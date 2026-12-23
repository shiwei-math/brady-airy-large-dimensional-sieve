# Universal Airy Critical Law for Large-Dimensional Sieves, Extremal Finite Tables, and Exponential-Sum Cutoffs

**Resolving Brady's Conjecture 1**

Shiwei Chen, Nanjing Tech University, Nanjing 211816, China

[0009-0001-2523-700X](https://orcid.org/0009-0001-2523-700X) |
[zabc@njtech.edu.cn](mailto:zabc@njtech.edu.cn) | Revised December 24, 2026

[Read the paper](main.pdf) | [LaTeX source](main.tex) | [Exact certificates](verify_certificates.py) | [Cite the public version](CITATION.cff)

Set $L_\kappa=(\kappa/3)^{1/3}$. In the transition region
$(s_\kappa-2\kappa)/L_\kappa\to t$, Brady's two optimal sifting functions
tend to $1-A(t)$ and $1+A(t)$. The last point $t_*$ of the plateau
$A(t)=1$ is strictly negative. Thus

$$
\beta_\kappa=2\kappa+t_* L_\kappa+o(L_\kappa).
$$

This proves [Brady's Conjecture 1](https://notzeb.com/phd-thesis.pdf#page=10).

## Independent work

Huixi Li independently obtained the same asymptotic expansion of the sifting
limit and the same limiting transition profiles in
[*Optimal sieve bounds and the parity problem in the critical range*](https://hexagonmath.org/2612.06030v1),
[Theorem 1.2](https://hexagonmath.org/pdf/2612.06030v1#page=2) and
[Theorem 2.1](https://hexagonmath.org/pdf/2612.06030v1#page=7).
In our notation Li's extremal function is $A(t)$, by the substitution
$b(z)=h(z^2)$, and $c_*=-t_*/3^{1/3}$. Theorem 4.1 of this paper uses
Brady's individual remainder bounds. Li defines the optimal sifting functions
with a parameter-dependent constant multiplying the sum of absolute remainders.
Li's sifting limit and our Theorem 4.2 both use coefficient one for the positivity
question. Agreement of the limiting profiles alone does not identify these
finite-parameter extremal problems.

## Sieve conventions and order of limits

- **[Brady (6.1)](https://notzeb.com/phd-thesis.pdf#page=87).** For each
  $\kappa$ fix a multiplicative $K$ with $g(p)=K(p)/p\in[0,1)$ and
  $\sum_{p\le x}g(p)\log p\sim\kappa\log x$. Require
  $|A_d-z^s g(d)|\le d g(d)$ for every squarefree product of primes
  $p<z$, including $d=1$. Theorems 4.1 and 10.1 first take the lower
  and upper limits as $z\to\infty$ at fixed $\kappa,K,s$, then let
  $\kappa\to\infty$. The starting point in $z$ may depend on $K$.
- **[Ford, Definition 2](https://ford126.web.illinois.edu/sieve2023.pdf#page=37).**
  Use $P(z)=\prod_{p\le z}p$ and the
  [dimension bound](https://ford126.web.illinois.edu/sieve2023.pdf#page=18)
  with fixed $B$. Write $R(u)=\sum_{d\mid P(z),\,d\le z^u}|A_d-Xg(d)|$.
  For fixed $t>t_*$ and large $\kappa$, Theorem 4.2 gives
  $S\ge c_{\kappa,t}XV(z)-R(2\kappa+tL_\kappa)$ with $c_{\kappa,t}>0$
  for $z\ge z(\kappa,B,t)$. The expansion here concerns the **asymptotic
  positivity threshold** only. No uniformity down to small $z$ is asserted.
- **[Li (1)–(3)](https://hexagonmath.org/pdf/2612.06030v1#page=1).**
  For $u>1$ with the same inclusive cutoff and dimension bound, the error allowed
  for a proposed main coefficient $a$ is $C(\kappa,B,u,a)R(u)$ for either
  optimal curve. For positivity the error is $R(u)$, and the positive
  main coefficient may depend on $B$. Li's Theorem 1.2 gives the sieve
  limits uniformly for $t$ in compact intervals. Theorem 2.1 gives the
  corresponding symmetric limits for finite tables.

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

Here $t=q/L_\kappa$ grows with $\kappa$ after the inner limit in $z$.
In [Li's profile asymptotic, §3.3](https://hexagonmath.org/pdf/2612.06030v1),
one takes $\kappa\to\infty$ at fixed $t$ before letting $t\to\infty$.
The logarithmic law in Theorem 10.1 extends to $q/\kappa\to0$. The
relative leading term when $q/\sqrt\kappa\to c>0$ remains open.

## Version history

- **December 24, 2026 (v2).** Added the comparison with Li's
  independent work and clarified the remainder conventions and order of
  limits. The theorem statements and certificate code are unchanged.
- **December 22, 2026 (public v1).** [Hexagon 2612.05870v1](https://hexagonmath.org/2612.05870v1)
  and [Zenodo v1.0.0, DOI 10.5281/zenodo.25515415](https://doi.org/10.5281/zenodo.25515415)
  identify the original manuscript and archived release.

## Reproduce the finite checks

Use Python 3 with SymPy (tested with Python 3.14 and SymPy 1.14.0).
Run this command from the repository root.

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
| `python -O verify_certificates.py` | 1 | The verifier refuses to run with assertions disabled. |
| `python -B verify_certificates.py --mutate` | 1 | Reversing the residue sign breaks the horizontal integral identity. |
| `python -B verify_certificates.py --unknown` | 2 | Unsupported argument. |

## Build and integrity

Create a directory named `build` to keep the rebuilt PDF separate from the
distributed copy.

```sh
tectonic -X compile --keep-logs --outdir build main.tex
```

[SHA256SUMS.txt](SHA256SUMS.txt) covers the manuscript source, PDF, verifier,
README, license and citation metadata. To check the files with GNU coreutils,
run `sha256sum -c SHA256SUMS.txt` before replacing the PDF. Rebuilds may
differ in timestamps or TeX resources.

Released under the [MIT License](LICENSE).
