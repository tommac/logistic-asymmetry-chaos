# Spontaneous reflection-symmetry breaking, odd-moment rigidity, and an entropy–asymmetry inequality for the logistic family

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24909025.svg)](https://doi.org/10.5281/zenodo.24909025)

## Abstract

Although the logistic map $f_r(x) = r x(1 - x)$ on $[0, 1]$ ($r \in (0, 4]$) is invariant under reflection $\mathcal{R}(x) = 1 - x$ across $x = 1/2$, its stationary Borel probability measures $\mu \in \mathcal{M}_{\mathrm{inv}}(f_r)$ exhibit universal reflection-symmetry breaking outside two isolated parameters. Write $\mathcal{A}_{\mathrm{TV}}(\mu) = \sup_{B \subseteq [0,1]}|\mu(B) - \mu(\mathcal{R}(B))| = \frac{1}{2}\|\mu - \mathcal{R}_*\mu\|_{\mathrm{TV}} \in [0, 1]$ for total-variation reflection asymmetry. We prove four elementary pen-and-paper results: (i) for every $r > 0$, every even central moment $\int (x - 1/2)^{2k}\,d\mu$ is an explicit affine function of the odd moments $(\int (x - 1/2)^{2j-1}\,d\mu)_{j=1}^k$, so $\mu \mapsto \mu - \mathcal{R}_*\mu$ is injective on $\mathcal{M}_{\mathrm{inv}}(f_r)$ (failing at degree $4$ on $[0, 1]$); (ii) Kolmogorov–Sinai entropy obeys $h_\mu(f_r) \ge (\ln 2)(1 - \mu(\{1/2\}) - \mathcal{A}_{\mathrm{TV}}(\mu))$ for all $r \in (0, 4]$ and $\mu \in \mathcal{M}_{\mathrm{inv}}(f_r)$; (iii) $\operatorname{Per}(f_r) \cap \mathcal{R}(\operatorname{Per}(f_r)) \subseteq \{1/2\}$ for all $r > 0$, and on $(0, r_\infty]$ we have $\inf_\mu \mathcal{A}_{\mathrm{TV}}(\mu) = 1 - 2^{-m}$ at superattracting $2^m$-cycles and $1$ elsewhere, giving mutual singularity of $\mu$ and $\mathcal{R}_*\mu$ on the Feigenbaum attractor; and (iv) a post-critical preimage cascade forces $\inf_\mu \mathcal{A}_{\mathrm{TV}}(\mu) \ge \frac{1}{32}\sqrt{4 - r}$ on $[3, 4]$, while reflection symmetry alone singles out $\delta_{1/2}$ at $r = 2$ and $\mu_4(dx) = (\pi\sqrt{x(1-x)})^{-1}dx$ at $r = 4$ among all Borel invariant measures without assuming absolute continuity or trigonometric conjugacy.

## What was done

- Universal odd-moment rigidity (Theorem 1) and degree-4 sharpness (Proposition 2): for every r > 0 and every f_r-invariant Borel probability measure mu on [0, 1], each even central moment int (x - 1/2)^(2k) d mu is an explicit affine function of the odd central moments (mu_1, mu_3, ..., mu_{2k-1}), making mu -> mu - R_* mu injective on M_inv(f_r), whereas a symmetric degree-4 polynomial map admits distinct reflection-symmetric invariant measures.
- Kolmogorov-Sinai entropy-asymmetry inequality and Feigenbaum mutual singularity (Theorem 3): proves h_mu(f_r) >= (ln 2)(1 - mu({1/2}) - A_TV(mu)) directly from finite-partition Shannon entropy without Rokhlin disintegration, establishes Per(f_r) cap R(Per(f_r)) subseteq {1/2}, and proves inf_mu A_TV(mu) = 1 - 2^(-m) at superattracting 2^m-cycles and 1 elsewhere on (0, r_infty] (including mutual singularity mu perp R_* mu on the Feigenbaum attractor).
- Global phase diagram, sqrt(4 - r)/32 cascade barrier, and measure-free characterization of full chaos at r = 4 (Theorem 4): proves inf_mu A_TV(mu) >= sqrt(4 - r)/32 across [3, 4] via a post-critical preimage cascade, and shows without assuming absolute continuity or trigonometric conjugacy that reflection symmetry singles out delta_{1/2} at r = 2 and the Ulam-von Neumann arcsine law mu_4 at r = 4 with h_{mu_4}(f_4) = ln 2.

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (10 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; ~1 second) checking exact rational central-moment recurrences, OGF identities, arcsine Jacobian invariance, period-2 factorizations, binary-entropy chord bounds, post-critical cascade bounds, and the degree-4 Cantor counterexample. |
| [`anc/verification-output.txt`](anc/verification-output.txt) | What the scripts printed when this version was built |

## Checking the computations

```bash
python3 anc/verify.py
```

## Citing this paper

```bibtex
@misc{maciejewski2026logisticasymmetry,
  author = {Maciejewski, Tom},
  title  = {Spontaneous reflection-symmetry breaking, odd-moment rigidity, and an entropy–asymmetry inequality for the logistic family},
  year   = {2026},
  note   = {Preprint},
  doi    = {10.5281/zenodo.24909025},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
