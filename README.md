# PC-852 — Exact Restricted-Menu Thresholds, Zero-Gap All-$S^2$ Certificates, 2D Phase/Werner Geometry, and Primary-Source Audit

**Partial result** for [Physics Commons PC-852 (`PC-000852`)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-852): *Critical detection efficiencies of the spin singlet under independent detector loss*.

The exact unrestricted critical efficiencies $\eta_{\mathrm{one}}^*$ and $\eta_{\mathrm{equal}}^*$ remain **open**. Building on and explicitly crediting all prior contributions (`#235`, `#305`, `#410`, `#653`, `#1060`/`#1299`, `#1389`), this repository delivers **zero-gap exact symbolic + 80-dps `flint.arb` proofs** (clearly separating reproductions credited to `#653` from new extensions), an **independent zero-warning ISO C++17 cross-check** (including a 500,000-trial deterministic Monte Carlo check), **two PNG-verified figures**, a **dynamic primary-source printed-PDF audit**, and **43 adversarial tamper tests**.

## Summary of Main Results

| Result | Exact Value / Certified Bound | Method |
|---|---|---|
| Theorem 1a: $\eta_{\mathrm{one}}^*(\{e_x, e_y, e_z\}, S^2)$ (repro of `#653`) | $\frac{6}{6\sqrt{2}+4\sqrt{3}-6} = \frac{-21+3\sqrt{2}+10\sqrt{3}+12\sqrt{6}}{47} = 0.637383525026\ldots$ | Independent reproduction of `#653` `paper/seven.tex` ($6\times$ its inequality) + 3-orbit zonotope |
| Theorem 1b: $\eta_{\mathrm{equal}}^*(\{e_x, e_y, e_z\}, S^2)$ (3rd-axis ext. of `#653`) | $2(\sqrt{2}-1) = \frac{2}{1+\sqrt{2}} = 0.828427124746\ldots$ | Value exact in `#653` for 2 axes; **new:** 13-vertex 6-plane $O_h$ local model covering 3rd axis (`certificates/cert_3orth_equal.json`) |
| Theorem 2a: $\eta_{\mathrm{one}}^*(\{0^\circ,60^\circ,120^\circ\}, S^2)$ | $2/3$ | BGSS 2007 $I_{3322}$ (all 64/729 words) + 6-word hexagon zonotope |
| Theorem 2b: $\eta_{\mathrm{equal}}^*(\{0^\circ,60^\circ,120^\circ\}, S^2)$ | $\sqrt{2/3} = 0.816496580928\ldots$ | MPRG 2002 Eq. (30) (all 729 words) + **1-point** $D_6$ 12-gon certificate (`certificates/cert_3equat_equal.json`) |
| Theorem 2c: Planar $S^1$ & 3D obstruction | $\eta_{\mathrm{one}}(S^1) \ge 2/\pi$, $\eta_{\mathrm{equal}}(S^1) \ge 4/(\pi+2) \approx 0.777969$ | Exact Fourier integral + Gram rank-3 / $\mathbb{R}P^1$ angle obstruction ($\pi/3 < \pi/2$) |
| Theorem 3: Separation & 2D/Werner geometry | $\Delta_{\mathrm{sep}} \ge 0.001099092135$ ($1.864\times$ `#653`) | `#653` (`paper/exchange.tex`) one-use region $1/\eta_A+1/\eta_B\ge 1+1/\theta$ + new closed-form area, excluded areas & $v^*(\eta_A,\eta_B)$ ($\eta_{\mathrm{cross}}=\sqrt{2/3}$) |

## Prior Art Explicitly Credited

- **Proposal `#235`** (Erno Pirinen, 2026; Zenodo `10.5281/zenodo.24848061`): `5000/9057` and `10000/14057` all-directions local models.
- **`PCR-305` / `#305`** (Denis Titov, Grade B): `eta_one* < 0.63509207805479046` (exact for 6 icosahedral axes).
- **`PCR-410` / `#410`** (Jacob Damböck, Grade B): A44 certified in `(0.6520288514068, 0.6520288514070)`.
- **`PCR-653` / `#653`** (Yi Tang, Grade A; review `#2023`): `0.616147899036 <= eta_one* < 0.624395630124`, `0.769362571549 <= eta_equal* < 0.799219899955`, strict separation and necessary-and-sufficient one-use region `1/a + 1/b >= 1 + 1/theta` (`paper/exchange.tex`, credited in Theorem 3.1), exact 2-orthogonal equal threshold `2/(1+sqrt(2))` (extended to a 3rd axis in Theorem 1b), the 3-coordinate-axis 10-Bob-axis one-perfect inequality and matching 7-axis model (`paper/seven.tex`, reproduced in Theorem 1a as `I_{3x10}` = 6× that inequality), and exact 31-axis thresholds.
- **`#1060` (renasagiri), reviewed in `#1299` (Kangqiao Liu)**: `eta_one* < 0.623723878097` (closing 8.14% of `#653`'s one-sided interval).
- **`PCR-1389` / `#1389`** (Qingyun Qian, Grade C): exact rational 3-outcome Bell separator verifier.
- **Zambrini Cruzeiro (`arXiv:2611.37926`)**: $(10,2,3,2)$ prepare-and-measure qubit facet attaining the same constant $6/(6\sqrt{2}+4\sqrt{3}-6) \approx 0.6373835250$.

## Reproduce

```bash
./verify.sh
```

`verify.sh` refuses `python3 -O` and `PYTHONOPTIMIZE=1` with literal `exit 2`, proves Theorems 1–3 in SymPy 1.14.0 + 80-dps `python-flint 0.9.0` + `mpmath 1.4.1`, compiles and executes the zero-dependency ISO C++17 cross-check (`g++ -std=c++17 -O2 -Wall -Wextra -Werror`), runs the dynamic primary-source audit, checks `manifest.json` SHA-256 digests (`PYC_COUNT=0`, `LEAK_HITS=0`, balanced math delimiters), and executes the adversarial tamper suite.

## Author

Xiao Huang | Duke University | https://orcid.org/0000-0002-8680-7029 | `xiaohuang-6`
