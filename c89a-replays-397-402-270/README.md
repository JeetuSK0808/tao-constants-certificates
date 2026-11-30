# Independent exact replays of three C_89 (K_4) upper bounds: #397, #402 and #270

Targets on teorth/optimizationproblems `constants/89a.md` (consolidated in #460):

| Row | Claim | Certificate (data only) | SHA-256 |
| --- | --- | --- | --- |
| [Ina2026], #397 | 0.0301388366* | `c89_w3_D24.json.gz`, emirhaninan/ramsey-multiplicity-k4 @ `397ce2b` (Zenodo 10.5281/zenodo.24517224) | `cf3f08ce…0246` |
| [Asl2026], #402 | 0.0301388385* | `c89_stepgraphon_3840_D20.json.gz` + `automorphisms.json`, oaslam2/c89-k4-ramsey-multiplicity @ `310fb89` | `dfe3d883…fd39`, `37826c5a…4fa7` |
| [Pat2026], #270 | 0.0301388585* | `c89_stepgraphon_D30_round2.json.gz`, vidigoat/optimization-records @ `9f82508` | `60ebbced…f8bd7` |

Hashes are in `SHA256SUMS.txt`. The first two agree with the hashes the claimants published.

## Independence

Only the certificate files above were downloaded (`fetch.sh`). None of the claimants' code was read or run.
`src/k4exact.py` was written for this replay. Before any real run, it compares itself with brute-force enumeration
of all $n^4$ vertex tuples in exact fractions on 24 small random cases, covering all three modes: 0 mismatches.

## Method

Every certificate is a step graphon with $n$ equal blocks and red numerators $R$ over $D$. With $B = D - R$,

$$c_4 = \frac{1}{n^4 D^6} \sum_i \Big(\operatorname{tr}\big((\operatorname{diag}(R_i)R)^3\big) + \operatorname{tr}\big((\operatorname{diag}(B_i)B)^3\big)\Big),$$

and only $j, k, l$ in the support of row $i$ contribute. The integer numerator is computed modulo primes below $10^6$
with float64 products of residues, which are exact because every dot product stays below $n p^2 < 2^{53}$.
The residues are combined by CRT and confirmed by one extra prime.

- **#402 and #270 (3840 blocks).** Each of the 7 permutations in `automorphisms.json` is checked entrywise on each
  matrix ($R_{g(a)g(b)} = R_{ab}$ for all $a, b$) before it is used. The orbits are recomputed here (128 orbits, of sizes 20 and 40),
  and the sum runs over orbit representatives weighted by orbit size. The same 7 permutations are automorphisms of the #270 matrix too.
- **#397 (7680 blocks, no symmetry).** Blocks $2i, 2i+1$ form pairs. Let $P_{ij} = R'_{2i,2j}$ and let $X$ be the
  symmetrised $R'_{2i,2j+1}$. Then $R''_{(i,s),(j,t)} = (A_{ij} + st\,d_{ij})/(2D)$ with $A = P + X$ and $d = P - X$ is an exact
  sign split, and over the signs only the empty set, the 4 triangles and the 3 four-cycles of $K_4$ survive:
  $\text{num}(R'') = \text{num}(A, 2D) + N_3 + N_4$, with
  $N_3 = 4\sum d_{ab}d_{bc}d_{ca}(T^A_{abc} - T^B_{abc})$ and $N_4 = 3\sum d_{ab}d_{bc}d_{ce}d_{ea}(A_{ac}A_{be} + B_{ac}B_{be})$.
  The certificate differs from this form on 12 unordered block pairs. Their contribution is added exactly by telescoping
  over the six edges, $\prod a_t - \prod b_t = \sum_t (\prod_{s<t} b_s)(a_t - b_t)(\prod_{s>t} a_s)$ with $a = R'$ and $b = R''$, so
  every 4-tuple of the 7680 blocks is accounted for.

## Results (`results/`)

| Row | Exact $c_4$ | Primes | Matches the claim | Printed bound one unit lower |
| --- | --- | --- | --- | --- |
| #397 | 73070278155526479765345578606645339095483962096083909137 / 2424455836135488232949728695296387575646833376892026880000 = 0.030138836544862935… | 11 + check | identical fraction | 0.0301388365 fails |
| #402 | 6805200387067290866396884884379290943985215243 / 225795045135122559308049147510564660248051712000 = 0.030138838445258415… | 9 + check | identical fraction | 0.0301388384 fails |
| #270 | 31383468324407329838135970970371081393990727093313271428891812741 / 1041295852679825698551191435837073366434387539971249757275291648000 = 0.030138858465286730… | 12 + check | identical fraction | 0.0301388584 fails |

Run times on an Apple M5 Pro shared with other jobs: #402 and #270 about 30 minutes each on 2 processes, #397 about
3 hours on 4 processes.

```
./fetch.sh
./run.sh      # needs numpy
```

Conflict of interest: the replayer is the author of [SK2026], which all three constructions refine and improve on,
and he opened the #460 consolidation. Written with Claude Code (Anthropic).
