# Replay: the lower bound [Roe89d], [Pin89c] on C_89d

Target: the lower-bound row on `constants/89d.md` of
[teorth/optimizationproblems](https://github.com/teorth/optimizationproblems),

    C_89d >= 1.69556e-9 = 42389/25000000000000   [Roe89d], [Pin89c]

from A. Röhrig's write-up
([AndreRoehrig/optimization-constants-certificates @ 3d7a6b8](https://github.com/AndreRoehrig/optimization-constants-certificates/tree/3d7a6b8f49496d5e7931dbdc45570453bc554435/c89d)).
The bound has three parts:

1. F_{6,6} >= 8280981029/250000000000000, from R. Pinho's round-3 K6 certificate [Pin89c];
2. F_{5,7} >= L/gamma = 19779979/9825630000000, from a new integer certificate on 8-vertex hosts
   built from the Parczyk-Pokutta-Spiegel-Szabo g_{5,7} flag vectors;
3. a neighbourhood lemma and exact rational steps: F_{6,7} >= 108516174651/10^18, then divide by 64.

**All three are replayed here.** Parts 1 and 2 match their stated minimum slacks exactly, and the arithmetic of
part 3 checks; the neighbourhood lemma itself was checked by hand.

## What was downloaded, and what was not used

- `c89d/README.md` of [Roe89d] at `3d7a6b8` (read for the statement, the rounding recipe and the lemma; no code,
  Lean file or bundled data from that repository).
- `c89c/round3/PROOF.md` and `certificates/c6_ordered_type8.cert.xz` of [Pin89c] at
  [`603b40c`](https://github.com/rpinho/math-certificates/tree/603b40c6fee0f0c8a5b6cfa2b07f6f96545fb857/c89c/round3)
  (`fetch.sh`). The certificate's SHA-256, compressed `6fc1a65e...16a3` and uncompressed `888552bb...3c94`,
  equals the values in A. Canli's #308 replay.

- `certificates/g_57.json` of Parczyk-Pokutta-Spiegel-Szabo from their Zenodo record
  [6602512](https://zenodo.org/records/6602512) (CC BY 4.0), as one byte range of `certificates.zip` (7.9 MB of
  247 MB; `fetch.sh`). Its size and CRC-32 match the zip's central directory, and its SHA-256
  `5d7b64c6...b7ba` equals the value [Roe89d] states for the copy it bundles. The format was taken from the PPSS
  paper ([arXiv:2206.04036](https://arxiv.org/abs/2206.04036), Prop. 4.2, eq. (11)) and flagmatic notation.

None of the submissions' scripts, Lean files, graph lists, receipts or reviews were read or run.

## Part 1: the K6 certificate (ordered roots, two colours)

The certificate has 340 blocks: one copy in each colour of 170 ordered-root blocks, (t,m) = (0,4), (2,3), (4,2),
(6,1) with 1, 2, 11 and 156 root types (every graph on t vertices). For every host H on 8 vertices it is checked
exactly that

    p_6(H) - a(H) >= b,

where `a(H)` sums, for each block, `Q_ij = sum_r L_ri L_rj / D^2` over the ordered root tuples whose labelled
root graph equals the block's type (in H, or in its complement for colour 1) and the ordered pairs of disjoint
extensions, divided by `C(8,t) t! C(8-t,m) C(8-t-m,m)` (`PROOF.md`).

- `src/classes.c` (from the c89c replay) lists the 12346 classes of 8-vertex graphs by orbit marking; their orbits
  cover all 2^28 labelled graphs once. No outside graph list is used.
- `src/prep2.py` forms `L^T L` exactly, checks every listed flag has the block's root graph exactly, that no two
  flags of a block are one class up to the extension vertices, that each block's types are distinct, and that
  every block lists every flag class of its type (340 of 340). `src/check2.c` evaluates every host in exact
  128-bit integers (headroom asserted: below 2^106).
- Regression: the round-2 order-8 certificate `c6_8.cert.gz` (root mode 0) through the new code gives its stated
  minimum slack `420281426482829/420000000000000000000000000`, as in the c89c replay.
- `src/slow2.py` is a separate evaluator (orbit-membership flag matching, Python fractions, `itertools`, each
  block on its own). It agrees exactly with `check2.c` on 9 hosts: the minimizer, its complement, a relabeling
  of the minimizer, the empty and complete graphs, and 4 random graphs.
- Controls: `b` raised by exactly the slack holds with minimum 0 at two graphs; raised by a further 10^-30 it
  fails on those two; all `L` and `D` scaled by 100 gives the same minimum; one six-root block scaled by 101/100
  instead fails on 50 classes.

**Result: exact match with Canli's replay.** All 12346 classes pass. The minimum slack is
`112016854832021/56000000000000000000000000` (about 2.0e-12), at two classes (a graph and its complement). The
same minimum comes out over all 1044 x 128 augmented hosts.

## Part 2: the five/seven-clique certificate

The claim of [Roe89d]: for every graph H on 8 vertices (edges blue),

    p_ind5(H) + gamma p_K7(H) - S(H) >= L,        gamma = 982563/10^4,  L = 19779979/10^11,

where `S(H)` is built from the PPSS g_{5,7} certificate by rounding its flag vectors.

- The PPSS file is a flagmatic certificate ("minimize 5: density; forbid 7:...", 12338 admissible graphs on 8
  vertices) with 170 types: 1, 2, 11 and 156 root graphs on 0, 2, 4 and 6 vertices, the same family as Pinho's
  round 3, and 13226 flags. Every flag's root graph equals its type exactly. For every type `qdash` is the
  identity and `r` is square, so the PPSS matrix is `Q = r r^T` and the flag vector of a flag is its row of `r`.
- `src/ppss57.py` multiplies every entry by 10^7 and rounds to the nearest integer, ties to even, in exact
  fractions (no entry is exactly halfway), and writes the result as a certificate in Pinho's format: ordered roots
  (root mode 1), D = 10^7, `Q_tau = V V^T / 10^14`. Flags absent from the file are zero, as in the recipe. The
  build is deterministic (SHA-256 of the written certificate `88ca5bcb...5ebf`).
- `prep2.py`, `check2.c` and `slow2.py` now take the objective as a list of terms (here
  `ind5:1,clq7:982563/10000`: independent 5-sets over C(8,5) plus gamma times 7-cliques over C(8,7)). The K6
  results through the changed code are unchanged (`results/regression_objective_change.txt`).
- Coverage: 169 of 170 blocks list every flag class of their type. The K6 root type lists 63 of 64; the missing
  flag contains a K7.
- `slow2.py` agrees exactly with `check2.c` on 10 hosts: the minimizer, its complement, a relabeling of it, the
  empty and complete graphs, K7 plus an isolated vertex, K8 minus an edge, and 3 random graphs.
- Controls: `L` raised by exactly the slack holds with minimum 0; raised by a further 10^-30 it fails on one
  class; all factors and D scaled by 100 gives the same minimum; one six-root block scaled by 101/100 instead
  fails on 3 classes.

**Result: exact match with the stated minimum excess.** All 12346 classes pass. The minimum excess is
`33269/1400000000000000` (about 2.38e-11), which is `95814720/4032000000000000000` as [Roe89d] states it,
attained at one class (the complete graph minus the six edges inside a 4-set). The same minimum comes out over all
1044 x 128 augmented hosts. The exact sum of the excess over the 12346 class representatives is
`660054890858414853396 / (8! 10^14)` (`results/f57_sum.txt`), the same number A. Canli reports in his independent
replay on #618 (posted 12 Dec 2026; only his comment was read, none of his code). Taking graphon expectations (the standard flag-algebra step: conditional on the
roots, the two tails are independent, so each block's expectation is a sum of squares) gives
`R_5 + gamma B_7 >= L`, and since gamma > 1, `F_{5,7} >= L/gamma`.

## Part 3: the deduction

`src/deduce.py`, exact integers:

- `L/gamma = (19779979/10^11)/(982563/10^4) = 19779979/9825630000000`, as stated.
- For t in [0,1], Hoelder with exponents 7 and 7/6 gives `a t^7 + b (1-t)^7 >= (a^(-1/6) + b^(-1/6))^(-6)`.
  With sixth roots bracketed by integer bisection, `a^(-1/6) + b^(-1/6) <= 14.4794118285942...` and
  `(108516174651/10^18)^(-1/6) >= 14.4794118300179...`, so `F_{6,7} >= 108516174651/10^18` follows from the two
  inputs (closed form about `1.08516174715e-7`).
- The diagonal step gives `F_{7,7} >= 108516174651/(64 * 10^18) = 1.695565228921875e-9 >= 42389/25*10^12`,
  margin about 5.2e-15.

The neighbourhood lemma (README of [Roe89d], "Counting both colours at a root") was read and checked by hand,
including the bound of the two red and the two blue terms by `R_k` and `B_l`. It is not machine-checked here.

## Scope

The finite inequalities of parts 1 and 2 and the exact arithmetic of part 3 are machine-checked here. The
graphon step from each finite inequality to its density bound, the neighbourhood lemma and the final sampling
remark are standard or were checked by hand, not by machine.

## Reproduce

    ./fetch.sh && ./run.sh

Written with Claude Code (Anthropic).
