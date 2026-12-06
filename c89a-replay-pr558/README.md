# Independent exact replay of the C_89 (K_4) upper bound in #558

Target on teorth/optimizationproblems `constants/89a.md`: the proposed row [Iqb2026], #558, claim 0.0301388356*.

| Row | Claim | Certificate (data only) | SHA-256 |
| --- | --- | --- | --- |
| [Iqb2026], #558 | 0.0301388356* | `c89_stepgraphon_3840_D20.json.gz` + `automorphisms.json`, abdulrahimiqbal/rsi-library @ `7bcba0f`, `examples/erdos_c89a` | `c343f8e8…f4e`, `37826c5a…4fa7` |

Both hashes agree with the ones in the pull request (`SHA256SUMS.txt`). `automorphisms.json` is byte-identical to the
[Asl2026] file used in `../c89a-replays-397-402-270`.

## Independence

Only the two data files above were downloaded (`fetch.sh`). None of the claimant's checkers (`verify_int128`, `verify_crt`,
`verify_symmetry_free_gpu.py`) or search code was read or run. `src/k4exact.py` is byte-identical to
`../c89a-replays-397-402-270/src/k4exact.py`, written for the earlier replays of #397, #402 and #270. It starts with its
self-test against brute-force enumeration of all $n^4$ vertex tuples in exact fractions on 24 small random cases: 0 mismatches.

## Method

Same as `../c89a-replays-397-402-270` for the 3840-block rows. The certificate is a step graphon with $n = 3840$ equal blocks
and red numerators $R$ over $D = 2^{20}$. With $B = D - R$,

$$c_4 = \frac{1}{n^4 D^6} \sum_i \Big(\operatorname{tr}\big((\operatorname{diag}(R_i)R)^3\big) + \operatorname{tr}\big((\operatorname{diag}(B_i)B)^3\big)\Big).$$

Each of the 7 permutations in `automorphisms.json` is checked entrywise on the matrix ($R_{g(a)g(b)} = R_{ab}$ for all $a, b$)
before it is used. The block orbits are recomputed here (128 orbits, of sizes 20 and 40), and the sum runs over orbit
representatives weighted by orbit size. The integer numerator is computed modulo primes below $10^6$ with float64 products
of residues, which are exact because every dot product stays below $n p^2 < 2^{53}$. The residues are combined by CRT and
confirmed by one extra prime.

## Result (`results/pr558_orbits.txt`)

| Row | Exact $c_4$ | Primes | Matches the claim | Printed bound one unit lower |
| --- | --- | --- | --- | --- |
| #558 | 3402599865074642607619208992710681433031188189 / 112897522567561279654024573755282330124025856000 = 0.030138835535903141… | 9 + check | identical fraction | 0.0301388355 fails |

The pull request's other stated numbers were also checked in exact rational arithmetic (no certificate needed): its raw red
and blue sums add to its raw total numerator, the raw denominator is $3840^4 \cdot 2^{120}$, the raw total reduces to the
stated fraction, and its three exact margins equal [Ina2026], [Asl2026] and [SK2026] minus the claim, using the exact
fractions of those rows (the first two from `../c89a-replays-397-402-270`, the third from `../c89-k4-ramsey-multiplicity`).

Scope: this computes the step-graphon density $c_4(W)$ (blocks may repeat). The inequality $C_{89} \le c_4(W)$ is the
standard blow-up bound used by every step-graphon row on the page and is not part of the replay.

Run time on an Apple M5 Pro shared with other jobs: about 5 minutes on 2 processes.

```
./fetch.sh
PY=/path/to/python-with-numpy ./run.sh
```

Conflict of interest: the replayer is the author of [SK2026], which this construction refines (through [Asl2026]), and he
opened the #460 consolidation and #561, which records his replays of the other 89a rows. Written with Claude Code (Anthropic).
