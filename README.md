# Verification code and data for Optimization Constants contributions

This repository holds only the certificates, checkers and data that back contributions to Terence Tao's
[Optimization Constants in Mathematics](https://github.com/teorth/optimizationproblems) repository, following its
CONTRIBUTING rule that supporting code and data live outside that repository. Each folder is self-contained, and each
pull request there links a pinned commit here.

| Folder | Constant | What it supports |
|---|---|---|
| `c5b-erdos757-small-n/` | C_5b (Erdős problem #757) | Exact values f(n) for 6 ≤ n ≤ 15 and n = 17, 19, 21: explicit (4,5)-sets plus an exact checker |
| `c31-chvatal-sankoff-replay/` | C_31 (Chvátal–Sankoff, binary) | Independent replay of Lueker-automaton upper bounds (h = 8, 9, 10, all certified) |
| `c1c-autocorrelation-replay-pr344/` | C_1c (Barnard–Steinerberger autocorrelation) | Independent exact replay of the lower bound 0.4103598711 of PR #344 (two implementations, every lag) |
| `c1b-overlap-replay-pr359/` | C_1b (Erdős minimum overlap) | Independent exact replay of the upper bound 0.3808585498 of PR #359 (two implementations, every shift) |
| `c1c-autocorrelation-replay-pr344-k1048576/` | C_1c (Barnard–Steinerberger autocorrelation) | Independent exact replay of the current lower bound 0.4103780000 of PR #344 (K = 2^20; two implementations, every lag) |
| `c1a-c1d-autoconvolution-replay-pr345-346/` | C_1a (Sidon autocorrelation), C_1d (signed autoconvolution) | Independent exact replays of the upper bounds 1.5027427280 (PR #346) and 1.4546733414 (PR #345) (two implementations, every knot) |
| `c84b-sum-product-check/` | C_84b (sum-product exponent, Erdős #52) | Interval-arithmetic recheck of the [Al26] constant: c ≈ 0.000706 at the note's parameters, below 0.000714 at the regulator limit, so 0.000719 is not reached |
| `c1c-autocorrelation-replay-pr318-pr366/` | C_1c (Barnard–Steinerberger autocorrelation) | Independent replays of the lower bounds of PR #318 and PR #366 |
| `c1c-pr354-tail-check/` | C_1c | Where g = T in the PR #354 piecewise-polynomial certificate |
| `c89-k4-ramsey-multiplicity/` | C_89a (Ramsey multiplicity of K_4) | Upper bound 0.0301388794 [SK2026] |
| `c89a-split-replay-pr380/` | C_89a | Independent replay of the upper bound of PR #380 |
| `c89a-replays-397-402-270/` | C_89a | Independent exact replays of the upper bounds of PR #397, #402 and #270 |
| `c89b-k5-ramsey-multiplicity/` | C_89b (Ramsey multiplicity of K_5) | Upper bound 0.0016870052 [SK2026] |
| `c89c-k6-ramsey-multiplicity/` | C_89c (Ramsey multiplicity of K_6) | Upper bound 0.7422548616 · 2^-14 [SK2026] |
| `c89c-replay-pr410-pr412/` | C_89c | Exact replay of the upper bounds of PR #410 and #412 |
| `c89d-replay-dem2026/` | C_89d (Ramsey multiplicity of K_7) | Independent exact replay of the [Dem2026] upper bound 0.6825446529 · 2^-20 (PR #462) |
| `c89d-replay-pr495/` | C_89d | Exact three-density polynomial of the [Dem2026] family; zero-download exact replay of the upper bound 0.6614986139 · 2^-20 of PR #495 |
| `c89c-replay-pr504/` | C_89c | Zero-download exact replay of the upper bound 0.7406877630 · 2^-14 of PR #504 (2048-block sign-split graphon; general rooted counter, transitivity checked entrywise) |
| `c89d-replay-pr519/` | C_89d | Exact replay of the upper bound 0.661372438711 · 2^-20 of PR #519 (rule rebuilt from its PROOF.md; 53 class-preserving linear maps, 14 orbits; p = 0 matches the #495-replay polynomial) |

Related: the Ramsey certificate for R(3,33) ≥ 241 is archived separately on Zenodo, doi:10.5281/zenodo.23552014.

## AI use

The code, checkers and notes here were developed with Claude Code (Anthropic) under the direction of Satyajeeth
(Jeetu) Suresh Kannan. Every claim rests on finite data that the included checkers re-verify from the definitions.

Code: MIT. Data and text: CC BY 4.0.
