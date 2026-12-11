# Replay: the flag-algebra lower bound [Pin2026] on C_89c

Target: the lower-bound row on `constants/89c.md` of
[teorth/optimizationproblems](https://github.com/teorth/optimizationproblems),

    C_89c >= 25987181439/10^15 = 0.000025987181439 = 0.425773980696576 * 2^-14   [Pin2026]

from R. Pinho's `c89c/round2` certificate
([rpinho/math-certificates @ 0d82162](https://github.com/rpinho/math-certificates/tree/0d821621bab3d3d9408015f2679b89d5d5e9b379/c89c/round2)).

## What was downloaded, and what was not used

Only the two K6 certificate files at the pinned commit (`fetch.sh`). Both match
the SHA-256 values stated in the certificate's `PROOF.md` section 6
(`SHA256SUMS.txt`; `c6_8.cert.gz` also uncompressed). The format and the
inequality to check were taken from `PROOF.md` sections 2-3. None of the
submission's scripts, graph lists (`graph8.g6`, `graph9.g6`), receipts or
review were read or run.

## What is checked

The certificate stores, for each of 14 blocks, a list of flags and an integer
factor `L`, with `Q = L^T L / D^2`, so every `Q` is positive semidefinite by
construction (a sum of squares). The finite inequality (2) of `PROOF.md`,

    p_6(H) - a(H) >= b        for every 2-colouring H of K_9,

is checked exactly, where `p_6(H)` is the fraction of 6-sets that are
monochromatic and `a(H)` averages `Q[class(R,A), class(R,B)]` over root sets
`R` and ordered pairs of disjoint extensions `A, B`.

- `src/classes.c` lists the graphs on 8 vertices up to isomorphism by marking
  orbits over all 2^28 labelled graphs: 12346 classes whose orbits cover all
  268435456 labelled graphs exactly once (and 1044 on 7 vertices). No outside
  graph list is used.
- Every graph on 9 vertices is one of the 12346 classes plus a ninth vertex
  with one of 256 neighbourhoods, so checking these 3160576 graphs covers all
  of them (repeats are harmless).
- `src/prep.py` parses the certificate, forms `L^T L` exactly, checks that each
  listed flag has the block's root type and that no flag class is listed twice,
  and builds flag lookup tables by brute force over root and non-root
  permutations (root mode 0).
- `src/check.c` evaluates the inequality for every graph in exact 128-bit
  integers (headroom asserted: worst case below 2^97).
- `src/slow.py` is a second evaluator written separately (orbit-membership flag
  matching, Python fractions, `itertools`); it agrees exactly with `check.c` on
  17 graphs, including 4 relabelings of one graph that all give the same value.
- Controls: Goodman's bound 1/4 for monochromatic triangles, written as a
  one-block certificate, holds with slack exactly 0; the same certificate
  claiming 0.26 fails on every graph, by exactly 1/100.

## Result

Exact match.

- Order 9, `c6_9.cert` (the row's certificate): 3160576 graphs checked, 0
  failures. The minimum slack is
  `p_6(H) - a(H) - b = 7564739462625047/7560000000000000000000000000`
  (about 1.0006e-12), the same fraction `PROOF.md` section 4 states for
  `c6_9.cert`. So the certificate gives `p_6(H) - a(H) >= 0.0000259871824396...`
  on every 9-vertex graph, above the printed `0.000025987181439`.
- Order 8, `c6_8.cert.gz`: 133632 graphs (1044 seven-vertex classes x 128),
  0 failures, minimum slack `420281426482829/420000000000000000000000000`,
  again the stated fraction.
- `25987181439/10^15 * 2^14 = 0.425773980696576` exactly, as the row says.

Status on the page: this row is now a history row. The better lower bound
`0.000033123924116` [Pin2026r3] (round 3) is unasterisked after A. Canli's
replay. This replay is of the round-2 certificate only.

## Scope

This checks the finite inequality at order 9, which is what the certificate
asserts. The step from it to `C_89c >= b`, the standard averaging argument of
`PROOF.md` section 5, is not part of the replay.

## Reproduce

    ./fetch.sh && ./run.sh

Written with Claude Code (Anthropic).
