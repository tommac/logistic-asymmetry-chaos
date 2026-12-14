# Reflection asymmetry under non-commuting fiber symmetry, odd-moment rigidity, and an entropy–asymmetry inequality for the logistic family

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25205517.svg)](https://doi.org/10.5281/zenodo.25205517)

## Abstract

Every logistic map $f_r(x) = r x(1 - x)$ on $[0, 1]$ ($r \in (0, 4]$) obeys the fiber symmetry $f_r \circ \mathcal{R} = f_r$ under $\mathcal{R}(x) = 1 - x$; because $\mathcal{R}$ does not commute with $f_r$, $(f_r)_*(\mathcal{R}_*\mu) = \mu$ for every $\mu \in \mathcal{M}_{\mathrm{inv}}(f_r)$, so $\mathcal{R}_*\mu$ need not be $f_r$-invariant. Write $\mathcal{A}_{\mathrm{TV}}(\mu) = \sup_{B \in \mathcal{B}([0,1])}|\mu(B) - \mu(\mathcal{R}(B))| = \frac{1}{2}\|\mu - \mathcal{R}_*\mu\|_{\mathrm{TV}} \in [0, 1]$ for total-variation reflection asymmetry and $\mu_k = \int_{[0,1]}(x - 1/2)^k\,d\mu(x)$ for moments about $1/2$. We prove four results across $r \in (0, 4]$: (i) every even moment $\mu_{2k}$ is an explicit affine function of $(\mu_1, \mu_3, \dots, \mu_{2k-1})$ (though formal constant terms can vanish at $r \neq 2$, as demonstrated for $\mu_{12}$), making $\mu \mapsto \mu - \mathcal{R}_*\mu$ injective on $\mathcal{M}_{\mathrm{inv}}(f_r)$ (whereas rigidity fails on a symmetric degree-$4$ self-map); (ii) Kolmogorov–Sinai entropy obeys $h_\mu(f_r) \ge h_\mu(f_r, \mathcal{P}) \ge (\ln 2)(1 - \mu(\{1/2\}) - \mathcal{A}_{\mathrm{TV}}(\mu))$ for all $\mu \in \mathcal{M}_{\mathrm{inv}}(f_r)$; (iii) $\operatorname{Per}(f_r) \cap \mathcal{R}(\operatorname{Per}(f_r)) \subseteq \{1/2\}$, and combining our zero-entropy bound with unimodal entropy monotonicity, period-$2^m$ classification, and Feigenbaum critical-orbit aperiodicity on $(0, r_\infty]$ gives $\inf_\mu \mathcal{A}_{\mathrm{TV}}(\mu) = 1 - 2^{-m}$ at superattracting $2^m$-cycles and $1$ elsewhere; and (iv) combining a post-critical preimage cascade with a reflected inverse-branch backward Markov kernel proves $\frac{1}{32}\sqrt{4 - r} \le \inf_\mu \mathcal{A}_{\mathrm{TV}}(\mu) \le 2\sqrt{2}\sqrt{4 - r}$ for all $r \in [3, 4]$, while nonempty closed $f_r$- and $\mathcal{R}$-invariant sets exist iff $r \in \{2, 4\}$ (uniquely $\{1/2\}$ and $[0, 1]$) and $\mathcal{R}_*\mu = \mu$ uniquely selects $\delta_{1/2}$ ($r = 2$) and the arcsine law $\mu_4$ ($r = 4$).

## What was done

- Odd-moment rigidity on [0, 1] (Theorem 1 & Remark 2) and degree-4 counterexample (Proposition 3): proves that every centered even moment mu_{2k} of mu in M_inv(f_r) is an explicit affine function of (mu_1, mu_3, ..., mu_{2k-1}), making mu -> mu - R_* mu injective on M_inv(f_r), exhibits both nonhomogeneity at r = 4 and the 12th-moment formal constant-term sign change C_12(b) = b^2(b^4 + 15b^3 + 15b^2 + 16b + 3) in (-1/4, 0), and constructs distinct reflection-symmetric invariant measures for g(x) = 16 x(1 - x)(1 - 2x)^2.
- Kolmogorov-Sinai entropy-asymmetry inequality and zero-entropy singularity (Theorem 4): proves h_mu(f_r) >= h_mu(f_r, P) >= (ln 2)(1 - mu({1/2}) - A_TV(mu)) from finite-partition Shannon entropy, proves Per(f_r) cap R(Per(f_r)) subseteq {1/2}, and combines the zero-entropy bound with Milnor-Thurston entropy monotonicity, Block's period-2^m theorem, and Feigenbaum critical-orbit nonperiodicity to give Delta_TV(r) = 1 - 2^(-m) at superattracting 2^m-cycles and 1 elsewhere on (0, r_infty] (including mu _|_ R_* mu at r = r_infty).
- Exact pre-chaotic formulas, two-sided Theta(sqrt(4 - r)) scaling on [3, 4], and r in {2, 4} uniqueness (Theorem 5): proves exact Delta_TV and Delta_{W_1} formulas on (0, 3]; combines the post-critical preimage cascade lower bound with a reflected inverse-branch backward Markov kernel on [a_1, r/4] to prove (1/32) sqrt(4 - r) <= Delta_TV(r) <= 2 sqrt(2) sqrt(4 - r) for all r in [3, 4]; and proves uniqueness of both the nonempty closed invariant reflection-symmetric set (K = {1/2} at r = 2, K = [0, 1] at r = 4) and the reflection-symmetric invariant probability measure (delta_{1/2} at r = 2, arcsine mu_4 at r = 4).

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (12 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; RuntimeError guards) checking symbolic Q[r, u] centering, exact Q[b] formal constant-term polynomials C_2..C_14 and the C_12 sign change, Q(sqrt(5)) superattracting 2-cycle boundary case, central-binomial series in Q[[w]]/(w^20), Q[x] Jacobian and Q[r, x] period-2 identities, exact moments of Theta on Lambda_4, discrete backward-tree transitions of the inverse-branch kernel P, and floating-point sanity grids. |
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
  note   = {Preprint},
  doi    = {10.5281/zenodo.25205517},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
