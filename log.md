# PC-852 Work Log

## 2026-12-30 — Reconnaissance, prior art, and PDF sourcing
- Checked `OpenRSI-Foundation/physics-commons` (`--state all`) for `PC-852` / `PC-000852` and `"spin singlet" detection efficiency`.
- Found and explicitly recorded all prior contributions:
  - Problem proposal `#235` (Erno Pirinen, 2026-12-05).
  - `#305` / `PCR-305` (Denis Titov, 2026-12-07, Grade B): `eta_one* < 0.63509207805479046` (exact for 6 icosahedral axes).
  - `#410` / `PCR-410` (Jacob Damböck, 2026-12-09, Grade B): A44 certified in `(0.6520288514068, 0.6520288514070)`.
  - `#653` / `PCR-653` (Yi Tang, 2026-12-12, Grade A): `0.616147899036 <= eta_one* < 0.624395630124`, `0.769362571549 <= eta_equal* < 0.799219899955`, strict separation `eta_equal* > 2*eta_one*/(1+eta_one*)`, exact thresholds for 2 orthogonal, 7 (coord+body-diag), and 31 icosahedral axes. Community review `#2023`.
  - `#1060` (renasagiri, repo now 404), confirmed in community review `#1299` (Kangqiao Liu, 2026-12-16): `eta_one* < 0.623723878097` (closing 8.14% of `#653`'s one-sided interval).
  - `#1389` / `PCR-1389` (Qingyun Qian, 2026-12-16, Grade C): exact rational 3-outcome Bell separator verifier (up to 10×128 settings).
- Downloaded all 10 open arXiv PDFs into `cache/pdfs/` (outside `repo/`). Note `zenodo_24848061` PDF returned HTTP 403 and `SciPostPhysCore.6.2.028` PDF returned HTML; both files were deleted immediately without attempting any bypass, and metadata were verified via DataCite/Crossref APIs instead.
- Submitted Slurm job `64190287` (`shared_milan`) for Ghostscript PDF text extraction and PNG rendering of key card pages.

## 2026-12-30 — Discovery jobs launched on Slurm (`shared_milan`)
- Built exact $\mathbb{Q}(\sqrt{5})$ icosahedral group $A_5$ (60 proper rotations) and verified Burnside orbit counts on the 31 projective axes (`15` edges + `6` vertices + `10` faces): `120,714` orbits on `3^15`, `366,333` on `3^16`, `21` on `3^6`, `609` on `3^10`.
- Compiled zero-warning ISO C++17 orbit-cached separator `sep31_equal_fast` (`-O3 -Wall -Wextra -Werror -pthread`) and submitted Slurm discovery job `64190443` (`disc_eq31`) for continuous `(v, d, q)` HiGHS pricing LP column generation targeting `eta_equal* < 0.799219899955`.
- Submitted Slurm discovery job `64190454` (`disc_lower`) for nonzonal local-model dual-pricing exploring new azimuthal frequencies `m = 7, 9, 11, 15, 17` and cubic latitude boundary `t^3 - lambda w cos(m*phi)`.

## 2026-12-30 — Caught & documented errors during derivation/implementation
1. **3-equat role-exchange party swap:** Briefly wrote that a `(2/3, 1)` local model for `(3-equat, S^2)` role-exchanges to `(4/5, 4/5)` violating MPRG `sqrt(2/3)`; immediately caught that role-exchange puts `S^2` on Alice half the time, so it requires `(S^2, S^2)`, not `(3-equat, S^2)`.
2. **3-orth equal non-symmetrized `p`:** First numerical check on 3-orth equal at `2(sqrt(2)-1)` failed on 11/69 random Bob directions because `p` was not $O_h$-symmetrized; enforcing $O_h$-symmetry gave `0/285` failures and led to the exact algebraic solution `p0 = 0, p1 = 51-36*sqrt(2), p2 = 66*sqrt(2)-93, p3 = 43-30*sqrt(2)`.
3. **S^1 Fourier truncation trap:** Finite cutoff `K = 29` produced `C_0 = 1.5636 < pi/2` (`eta = 0.63956 > 2/pi`), which is pure Gibbs truncation leakage into `k >= 31`; exact `S^1` with `B_0 = sgn(cos theta)` fixes `h_0 = (pi/2) cos theta` and `eta = 2/pi`.
4. **4-tetra wrong scaling in R^3 projection:** Initial `4-tetra` LP dropped the component along `(1,1,1,1)` and gave spurious `0.9566`; full 81-word `R^4` LP with dense Bob directions gave `~0.644261`.
5. **Theorem 1 `arb` API & variable shadowing:** Fixed `mp.mpf(str(x.mid()))` to `x.str(75, radius=False)` and fixed loop variable `a2` shadowing `a2 = flint.arb(2).sqrt()` in `verify_1b` (renamed to `a_sqrt2`).
6. **Theorem 3 `ln(1/theta^2)` factor of 2:** SymPy caught a missing factor of `2` in the exact analytic one-use inner-region area integral `-2*theta^2/(1+theta)^2 * ln(theta)`. Also corrected mental estimate `0.0010973` vs certified `0.001099092135`.
7. **`check_hygiene.py` binary prefix filter:** Narrowed `rel.startswith("cpp/crosscheck")` to exact compiled binary names so `cpp/crosscheck.cpp` stays SHA-256 tracked in `manifest.json`.
8. **Zero-gap exact all-$S^2$ certificates (Theorems 1b & 2b):** Replaced initial floating-point grid checks and oscillating `lin3`/`trig5` fits with exact convexity proofs: for 3-equat equal ($\eta=\sqrt{2/3}$), a **single** vertex $P_2 = (1, 2-\sqrt{3})$ generates a circumscribing regular 12-gon under $D_6$; for 3-orth equal ($\eta=2(\sqrt{2}-1)$), a **6-plane** tangent polytope in the $O_h$ chamber $y_1\ge y_2\ge y_3\ge 0$ has exactly 13 vertices (rank 4–7), all verified identically (`=== 0`) in SymPy with every nonzero entry/slack $> 6\times 10^{-4}$.
9. **Slurm job cancellation notice:** Initial 5-CPU/8G jobs `64190287`, `64190443`, `64190454` were cancelled while pending (`CANCELLED by 116107`) before starting; consolidated into a single lightweight 2-CPU/3.5G job `64190829` (`pc852_work`), which extracted all 10 PDFs, rendered all 5 PNGs, and cached the 31-axis $I_h$ orbits (`120,714` and `366,333`) in 1.1s.
10. **Exploratory frontier runs (`64191331`, `pc852_disc2`):** Greedy+exact 31-axis column generation (`opt31_equal_v2.py`) reached `eta_g = 0.80678` (`K = 34` seeds), and `discover_lower.py 63` showed `m = 11, 17` gain `+0.000051` over `m = 3, 5, 13` at `L = 63` (`0.60685 -> 0.60690`) while cubic latitude profiles `t^3 - lambda w cos(m*phi)` received zero weight. Neither beats `PCR-653` or `#1060`/`#1299`, so no frontier record is claimed; both remain strictly credited to prior art.
11. **`T02`/`T03` tamper-test refinement (`64191662`, `pc852_ver1`):** Dropping a single edge from `I_{3x10}` preserves `max = 6` while reducing the saturating word count from `26` to `<26` and lowering `Q_one` by `sqrt(2)`; updated `T02`/`T03` to check both `(max, sat) != (6, 26)` and `Q_one` drop (`42/42` rejected).
12. **`T36` literal leak-pattern self-hit (`64191775`, `pc852_ver2`):** `check_hygiene.py` caught the literal path-leak string inside `T36` of `scripts/tamper_tests.py` (`LEAK_HITS=1`), and stale `scripts/__pycache__` was also removed. Updated `T36` to assemble the test string at runtime so the exact same leak check runs with `LEAK_HITS=0` and `PYC_COUNT=0` in the repository source.
