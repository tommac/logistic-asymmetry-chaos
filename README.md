# Reflection asymmetry under non-commuting fiber symmetry, odd-moment rigidity, and an entropy–asymmetry inequality for the logistic family

**Tom Maciejewski** · Published in [certXiv (`certxiv:2612.00041v4`)](https://certxiv.org/abs/certxiv:2612.00041v4), 2026 · [Download PDF](paper.pdf)

## Abstract

Every logistic map $f_r(x) = r x(1 - x)$ on $[0, 1]$ ($r \in (0, 4]$) obeys the fiber identity $f_r \circ \mathcal{R} = f_r$ under $\mathcal{R}(x) = 1 - x$, so $(f_r)_*(\mathcal{R}_*\mu) = \mu$ for every $f_r$-invariant Borel probability measure $\mu \in \mathcal{M}_{\mathrm{inv}}(f_r)$; because $\mathcal{R}$ does not commute with $f_r$, $\mathcal{R}_*\mu$ need not be $f_r$-invariant. Let $\mathcal{A}_{\mathrm{TV}}(\mu) := \frac{1}{2}\|\mu - \mathcal{R}_*\mu\|_{\mathrm{TV}} \in [0, 1]$ denote total-variation reflection asymmetry, $\Delta_{\mathrm{TV}}(r) := \inf_{\mu \in \mathcal{M}_{\mathrm{inv}}(f_r)} \mathcal{A}_{\mathrm{TV}}(\mu)$, and $\mu_k := \int_{[0,1]}(x - \frac{1}{2})^k\,d\mu(x)$. First, matching a post-critical preimage cascade against a reflected inverse-branch backward Markov kernel proves $\frac{1}{32}\sqrt{4 - r} \le \Delta_{\mathrm{TV}}(r) \le 2\sqrt{2}\sqrt{4 - r}$ for all $r \in [3, 4]$, alongside exact formulas on $(0, 3]$, uniqueness of nonempty closed sets $K \subseteq [0, 1]$ obeying $f_r(K) = K$ and $\mathcal{R}(K) = K$ ($K = \{\frac{1}{2}\}$ at $r = 2$, $K = [0, 1]$ at $r = 4$, none otherwise), and uniqueness of $\mathcal{R}$-symmetric invariant measures ($\delta_{1/2}$ at $r = 2$, the arcsine law $\mu_4$ at $r = 4$). Second, Kolmogorov–Sinai entropy obeys $h_\mu(f_r) \ge (\ln 2)(1 - \mu(\{\frac{1}{2}\}) - \mathcal{A}_{\mathrm{TV}}(\mu))$, forcing $\mathcal{A}_{\mathrm{TV}}(\mu) = 1 - \mu(\{\frac{1}{2}\})$ whenever $h_\mu(f_r) = 0$ and determining $\Delta_{\mathrm{TV}}(r)$ on the zero-entropy locus $I_0 = \{r : h_{\mathrm{top}}(f_r) = 0\}$. Third, every even moment $\mu_{2k}$ is an explicit affine function of $(\mu_1, \dots, \mu_{2k-1})$ (whose formal constant term can vanish at $r \neq 2$, as shown for $\mu_{12}$), making $\mu \mapsto \mu - \mathcal{R}_*\mu$ injective on $\mathcal{M}_{\mathrm{inv}}(f_r)$ (failing at degree $4$).

## What was done

- Exact pre-chaotic formulas, two-sided Theta(sqrt(4 - r)) scaling on [3, 4], and r in {2, 4} uniqueness (Theorem 5): proves exact Delta_TV and Delta_{W_1} formulas on (0, 3]; combines the post-critical preimage cascade lower bound with a reflected inverse-branch backward Markov kernel on [a_1, r/4] to prove (1/32) sqrt(4 - r) <= Delta_TV(r) <= 2 sqrt(2) sqrt(4 - r) for all r in [3, 4]; and proves uniqueness of both the nonempty closed invariant reflection-symmetric set satisfying f_r(K) = K and R(K) = K (K = {1/2} at r = 2, K = [0, 1] at r = 4) and the reflection-symmetric invariant probability measure (delta_{1/2} at r = 2, arcsine mu_4 at r = 4).
- Kolmogorov-Sinai entropy-asymmetry inequality and zero-entropy exact asymmetry identity (Theorem 4): proves h_mu(f_r) >= h_mu(f_r, P) >= (ln 2)(1 - mu({1/2}) - A_TV(mu)) from finite-partition Shannon entropy, proves Per(f_r) cap R(Per(f_r)) subseteq {1/2}, and proves self-contained on the zero-entropy locus I_0 that A_TV(mu) = 1 - mu({1/2}) for every mu in M_inv(f_r) (yielding Delta_TV(r) = 1 - 2^(-m) if 1/2 has minimal period 2^m and Delta_TV(r) = 1 if 1/2 is not periodic), with the classical specialization I_0 = (0, r_infty] separated explicitly.
- Odd-moment rigidity on [0, 1] (Theorem 1 & Remark 2) and degree-4 counterexample (Proposition 3): proves that every centered even moment mu_{2k} of mu in M_inv(f_r) is an explicit affine function of (mu_1, mu_3, ..., mu_{2k-1}), making mu -> mu - R_* mu injective on M_inv(f_r), displays all six formal constant-term polynomials C_2(b), ..., C_12(b) together with the 12th-moment sign change C_12(b) = b^2(b^4 + 15b^3 + 15b^2 + 16b + 3) in (-1/4, 0), and constructs distinct reflection-symmetric invariant measures for g(x) = 16 x(1 - x)(1 - 2x)^2.

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (13 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; RuntimeError guards) checking symbolic Q[r, u] centering, explicit Q[b] coefficient tables for C_2..C_12 (plus recursive C_14) and the C_12 sign change, Q(sqrt(5)) superattracting 2-cycle boundary case, central-binomial series in Q[[w]]/(w^20), Q[x] Jacobian and Q[r, x] period-2 identities, exact moments of Theta cross-checked against a 1,024-atom exact dyadic truncation, and 12-step floating-point backward-tree and sanity-grid diagnostics. |
| [`anc/verification-output.txt`](anc/verification-output.txt) | What the scripts printed when this version was built |

## Checking the computations

```bash
python3 anc/verify.py
```

## Citing this paper

```bibtex
@misc{maciejewski2026logisticasymmetry,
  author = {Maciejewski, Tom},
  title  = {Reflection asymmetry under non-commuting fiber symmetry, odd-moment rigidity, and an entropy–asymmetry inequality for the logistic family},
  year   = {2026},
  note   = {Published in certXiv (certxiv:2612.00041v4, TCB-2 verified)},
  url    = {https://certxiv.org/abs/certxiv:2612.00041v4},
}
```

## Status

Published in certXiv at [https://certxiv.org/abs/certxiv:2612.00041v4](https://certxiv.org/abs/certxiv:2612.00041v4) (`TCB-2` container-sandbox verified). Source and verification suite archived at [https://github.com/tommac/logistic-asymmetry-chaos](https://github.com/tommac/logistic-asymmetry-chaos). If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
