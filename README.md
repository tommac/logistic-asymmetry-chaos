# Reflection asymmetry under non-commuting fiber symmetry, odd-moment rigidity, and an entropy–asymmetry inequality for the logistic family

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25179574.svg)](https://doi.org/10.5281/zenodo.25179574)

## Abstract

Every logistic map $f_r(x) = r x(1 - x)$ on $[0, 1]$ ($r \in (0, 4]$) obeys the fiber symmetry $f_r \circ \mathcal{R} = f_r$ under $\mathcal{R}(x) = 1 - x$; because $\mathcal{R}$ does not commute with $f_r$, $(f_r)_*(\mathcal{R}_*\mu) = \mu$ for every $\mu \in \mathcal{M}_{\mathrm{inv}}(f_r)$, so $\mathcal{R}_*\mu$ need not be $f_r$-invariant. Write $\mathcal{A}_{\mathrm{TV}}(\mu) = \sup_{B \subseteq [0,1]}|\mu(B) - \mu(\mathcal{R}(B))| = \frac{1}{2}\|\mu - \mathcal{R}_*\mu\|_{\mathrm{TV}} \in [0, 1]$ for total-variation reflection asymmetry and $\mu_k = \int_{[0,1]}(x - 1/2)^k\,d\mu(x)$ for moments about $1/2$. We prove four results across $r \in (0, 4]$: (i) every even moment $\mu_{2k}$ is an explicit affine function of $(\mu_1, \mu_3, \dots, \mu_{2k-1})$, making $\mu \mapsto \mu - \mathcal{R}_*\mu$ injective on $\mathcal{M}_{\mathrm{inv}}(f_r)$ (whereas rigidity can fail on symmetric degree-$4$ self-maps of $[0, 1]$); (ii) Kolmogorov–Sinai entropy obeys $h_\mu(f_r) \ge (\ln 2)(1 - \mu(\{1/2\}) - \mathcal{A}_{\mathrm{TV}}(\mu))$ for all $\mu \in \mathcal{M}_{\mathrm{inv}}(f_r)$; (iii) $\operatorname{Per}(f_r) \cap \mathcal{R}(\operatorname{Per}(f_r)) \subseteq \{1/2\}$, and combining our zero-entropy bound with classical unimodal period-doubling theory on $(0, r_\infty]$ gives $\inf_\mu \mathcal{A}_{\mathrm{TV}}(\mu) = 1 - 2^{-m}$ at superattracting $2^m$-cycles and $1$ elsewhere (so $\mu \operatorname{per}p \mathcal{R}_*\mu$ at $r = r_\infty$); and (iv) a post-critical preimage cascade yields the lower bound $\inf_\mu \mathcal{A}_{\mathrm{TV}}(\mu) \ge \frac{1}{32}\sqrt{4 - r}$ on $[3, 4]$, nonempty closed sets $K \subseteq [0, 1]$ with $f_r(K) = K$ and $\mathcal{R}(K) = K$ exist if and only if $r \in \{2, 4\}$, and $\mathcal{R}_*\mu = \mu$ uniquely selects $\delta_{1/2}$ at $r = 2$ and the arcsine law $\mu_4$ at $r = 4$ among all Borel invariant measures.

## What was done

- Odd-moment rigidity on [0, 1] (Theorem 1) and failure on a symmetric degree-4 map (Proposition 2): for every r in (0, 4] and every f_r-invariant Borel probability measure mu on [0, 1], each even moment about 1/2, int (x - 1/2)^(2k) d mu, is an explicit affine function of the odd moments about 1/2 (mu_1, mu_3, ..., mu_{2k-1}), making mu -> mu - R_* mu injective on M_inv(f_r), whereas g(x) = 16 x(1 - x)(1 - 2x)^2 admits distinct reflection-symmetric invariant probability measures.
- Kolmogorov-Sinai entropy-asymmetry inequality and zero-entropy mutual singularity (Theorem 3): proves h_mu(f_r) >= (ln 2)(1 - mu({1/2}) - A_TV(mu)) directly from finite-partition Shannon entropy without Rokhlin disintegration (yielding the entropy-deficit lower bound A_TV(mu) >= 1 - mu({1/2}) - h_top(f_r)/ln 2), establishes Per(f_r) cap R(Per(f_r)) subseteq {1/2}, and—combining this bound with classical unimodal period-doubling input on (0, r_infty]—gives inf_mu A_TV(mu) = 1 - 2^(-m) at superattracting 2^m-cycles and 1 elsewhere on (0, r_infty] (including mu perp R_* mu at r = r_infty).
- Pre-chaotic formulas, sqrt(4 - r)/32 lower bound, and r in {2, 4} existence/uniqueness (Theorem 4): proves exact Delta_TV and Delta_{W_1} formulas on (0, 3], proves the lower bound Delta_TV(r) >= sqrt(4 - r)/32 on [3, 4] via a post-critical preimage cascade (which outperforms 1 - h_top(f_r)/ln 2 = 0 throughout the positive-entropy regime h_top(f_r) -> ln 2 as r -> 4^-), proves existence of a nonempty closed K subseteq [0, 1] with f_r(K) = K and R(K) = K iff r in {2, 4} (unique K = {1/2} at r = 2; non-unique at r = 4, e.g. [0, 1], while {1/2} is not f_4-invariant), and proves that R_* mu = mu singles out delta_{1/2} at r = 2 and the arcsine measure mu_4 at r = 4 (comparing with balanced inverse-branch measures and noting affinity sharpness at r = 4 via t mu_4 + (1 - t) delta_0).

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (12 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; RuntimeError guards) checking symbolic Q[r, u] centering and Q[r, x] period-2 factorizations, formal power-series Catalan identity in Q[[w]]/(w^20), symbolic Jacobian invariance of mu_4, exact rational moments of the infinite-digit Cantor law on Lambda_4, and certified interval checks of the binary-entropy chord and cascade bounds. |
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
  doi    = {10.5281/zenodo.25179574},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
