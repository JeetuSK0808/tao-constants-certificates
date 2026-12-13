# Replay of [Eri89d2026]: $C_{89d} \ge 4.7282007 \times 10^{-9}$

This is an independent exact replay of the lower bound on `constants/89d.md` proposed in teorth/optimizationproblems PR #753 (L. Eriksson, repository `lluiseriksson/ramsey-k7-flag-cascade` at commit `dc9778a`).

`./fetch.sh` downloads the inputs, which are not committed. `./run.sh` then reproduces every file in `results/` in about a minute. It needs a C compiler and Python 3, with no packages.

## What was downloaded, read and run

- **Downloaded, at commit `dc9778a20f79ed56660affa17f30a622a7f49683`:**
  - The 13 files `certificates/cert_*.json`.
  - `certificates/exact_q_summary.json` and `certificates/verification_manifest.json`.
  - `data/n7_flag_tables.txt`.
  - All SHA-256 hashes are in `results/downloaded_sha256.txt`. Each one equals the claimant's manifest (`results/manifest_check.txt`).
- **Read as text:** the README and the paper.
- **Not read or run:** none of the claimant's scripts, notebooks or other code.
- **Our own code:** every file here was written for this replay. `src/classes.c` comes from our earlier replay `../c89d-replay-roe89d`.

## Method

1. **Graphs.** `classes.c` lists the 1044 isomorphism classes of 7-vertex graphs by orbit marking over all $2^{21}$ labelled graphs. The orbits cover each labelled graph exactly once.
2. **Flag counts.** `check7.py` computes, for every graph and each of the 39 ordered-root blocks, the counts of ordered $(\theta, V_1, V_2)$ by flag pair. The blocks are:
   - $t=1$: 1 type, 20 flags;
   - $t=3$: 4 types, 72 flags;
   - $t=5$: 34 types, 32 flags.

   Here $\theta$ is an ordered root tuple inducing exactly the labelled type, and $(V_1, V_2)$ is an ordered split of the other vertices. This follows the paper's description only.
3. **Naming.** The certificate files give the integer matrices $R_b$ but not which matrix index is which flag. `n7_flag_tables.txt` is used only to recover that naming.
   - It lists the claimant's symmetrised counts per graph and block, in their own numbering.
   - `align.py` matches our counts to theirs by colour refinement, fixing their graph 0 to the edgeless graph. It then checks exact equality on all 13996 (graph, block) incidences.
   - Result: the graph set and type order agree. Within each block the flag order differs by a permutation of the root-adjacency bits (`results/alignment.json`).
   - The certificate check uses only our own counts. A relabelling is just naming, so it cannot make a false certificate pass. Any other relabelling that matched the table would give the same traces.
4. **Check.** For every graph $g$ we check
   $f(g) - \sum_b \mathrm{Tr}(A_{b,g} Q_b) \ge L$,
   with $Q_b = R_b^\top R_b / D^2$ and $L$ = `cert_num/cert_den`. All arithmetic is in exact Python integers and fractions. Red means edge. $R_k$ and $B_k$ are the red and blue $K_k$ densities. The objectives are:
   - `F57_g*`: $R_5 + \gamma B_7$, for $\gamma = 1/2, 267/500, 1, 2$;
   - `F66_b*`: $R_6 + \beta B_6$, for $\beta = 7/20, 9/20, 1/2, 3/5$;
   - `c6_n7`: $R_6 + B_6$;
   - `B6_R6free`: $B_6 + 100 R_6$;
   - `F37`: $R_3 + B_7$;
   - `F47`: $R_4 + B_7$.
5. **Deduction.** `cascade.py` takes the four certificate values the bound uses: $F_{5,7}(1)$, and $F_{6,6}$ at $1/2$, $9/20$ and $7/20$.
   - Step: $F_{6,7}(1) \ge \inf_t [t^6 F_{5,7}(t) + (1-t)^6 F_{6,6}(1-t)]$.
   - Concavity: $F(u) \ge (u/b)F(b)$ for $u \le b$, and $F(u) \ge F(b)$ for $u \ge b$, splitting $[0,1]$ into the paper's five pieces.
   - On each piece, a tangent to the convex lower envelope, evaluated exactly.
   - Final step: $C_{89d} \ge F_{6,7}(1)/64$.

## Results

- **All 12 certificates without a multiplier hold on all 1044 graphs** (`results/certificates.txt`). In each, the minimum slack is exactly 0, so the stated $L$ is the exact minimum.
- **Controls** (`results/controls.txt`). Each one fails, as it should:
  - swapping the colours: 56 graphs fail;
  - exchanging two flags of block (5,0): 4 graphs fail;
  - scaling that block's $R$ by $101/100$: 38 graphs fail;
  - raising $L$ by $10^{-30}$: 1 graph fails.
- **Inputs to the deduction.** The certificate values are at least the paper's rounded inputs:
  - $L_{57} = 14554831/10^{12}$;
  - $L_{66}(1/2) = 13070026/10^{12}$;
  - $L_{66}(9/20) = 12180654/10^{12}$;
  - $L_{66}(7/20) = 10146520/10^{12}$.
- **The deduction** (`results/cascade.txt`). From the rounded inputs it gives $F_{6,7}(1) \ge 3.02604860 \times 10^{-7} \ge 30260485/10^{14}$. The tight piece is $[1/2, 267/500]$, with a margin of about $10^{-14}$. Then $C_{89d} \ge 4.72820094 \times 10^{-9} \ge 47282007/10^{16}$.

## Scope

- **Covered:** the finite inequalities and the exact arithmetic.
- **Checked by hand:**
  - the graphon step and the neighbourhood recursion;
  - the concavity and tangent lemmas;
  - $C_{89d} \ge F_{6,7}(1)/2^6$, the same final step as [Roe89d].
- **Not checked:** `cert_F67_nbhd.json`. It carries a multiplier $\mu$, and the deduction does not use it.

The replay code and this report were written and run by Claude Code (Anthropic), an AI agent, on Jeetu SK's account. It should be read as an automated check, not as a human reader's.
