"""prep.py: read a flag-algebra certificate in the format of PROOF.md section 2
and write the exact data that check.c needs.

Format (PROOF.md): header n k D B b_num b_den root_mode; then B blocks, each
"t m type d h", a line of d flag codes, and h rows of d signed integers (the
factor L). The block matrix is Q = L^T L / D^2, so z^T Q z = sum_r (L_r z / D)^2
and Q is positive semidefinite by construction.

Root mode 0 (the only mode handled here): a (t,m)-flag is a graph on t+m
vertices, roots 0..t-1 and non-roots t..t+m-1, taken up to permutations of
the roots among themselves and of the non-roots among themselves (S_t x S_m).
Edge (i,j), i<j, is bit j(j-1)/2 + i.

For every block this script
  * computes Q_num = L^T L exactly (Python integers),
  * checks every listed flag has root graph isomorphic to the block's type,
  * checks no two listed flags are the same S_t x S_m class,
  * builds a lookup table raw flag code -> index in the block's list (or -1),
    by brute force over S_t x S_m,
  * and reports how many classes of the block's type the list covers.
A flag class missing from a list is harmless: it is a zero row and column of Q.

Output (text): n k, then the integer weights wK, T, and for each block
t m d, a type table, a flag table and Q_num. The finite inequality checked by
check.c, for every graph H on n vertices, is

  M_k(H) * wK - sum_b S_b(H) * w_b >= T,

with LCM = lcm(C(n,k), d_b), wK = (LCM / C(n,k)) * D^2, w_b = LCM / d_b and
T = ceil(b * LCM * D^2) (exact, since the left side is an integer). S_b(H) is the sum of
Q_num[i][j] over roots R, ordered disjoint m-sets A, B outside R. Dividing by
LCM * D^2 gives p_k(H) - a(H) >= b, inequality (2) of PROOF.md.
"""
import gzip
import itertools
import math
import sys


def pp(i, j):
    if i > j:
        i, j = j, i
    return j * (j - 1) // 2 + i


def relabel(code, s, f):
    out = 0
    for j in range(1, s):
        for i in range(j):
            if code >> pp(i, j) & 1:
                out |= 1 << pp(f[i], f[j])
    return out


def perms_tm(t, m):
    res = []
    for pr in itertools.permutations(range(t)):
        for pn in itertools.permutations(range(t, t + m)):
            res.append(list(pr) + list(pn))
    return res


def canon(code, s, perms):
    return min(relabel(code, s, f) for f in perms)


def read_tokens(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            for tok in line.split():
                yield int(tok)


def parse(path):
    it = read_tokens(path)
    n, k, D, B, bn, bd, mode = (next(it) for _ in range(7))
    blocks = []
    for _ in range(B):
        t, m, typ, d, h = (next(it) for _ in range(5))
        flags = [next(it) for _ in range(d)]
        L = [[next(it) for _ in range(d)] for _ in range(h)]
        blocks.append(dict(t=t, m=m, type=typ, d=d, h=h, flags=flags, L=L))
    rest = list(it)
    assert not rest, "trailing tokens"
    return dict(n=n, k=k, D=D, B=B, bn=bn, bd=bd, mode=mode, blocks=blocks)


def main():
    cert, out = sys.argv[1], sys.argv[2]
    C = parse(cert)
    n, k, D = C["n"], C["k"], C["D"]
    assert C["mode"] == 0, "only root mode 0 handled"
    assert 2 <= k <= n <= 9
    canon_cache = {}
    type_cache = {}

    def canon_table(t, m):
        key = (t, m)
        if key not in canon_cache:
            s = t + m
            P = perms_tm(t, m)
            canon_cache[key] = [canon(c, s, P) for c in range(1 << (s * (s - 1) // 2))]
        return canon_cache[key]

    def type_canon(t):
        if t not in type_cache:
            P = [list(p) for p in itertools.permutations(range(t))]
            type_cache[t] = [canon(c, t, P) for c in range(1 << (t * (t - 1) // 2))]
        return type_cache[t]

    dvals = []
    lines = []
    report = []
    seen_types = {}
    for bi, b in enumerate(C["blocks"]):
        t, m, d = b["t"], b["m"], b["d"]
        s = t + m
        assert t + 2 * m <= n
        Et, Es = t * (t - 1) // 2, s * (s - 1) // 2
        assert 0 <= b["type"] < (1 << Et) or (t <= 1 and b["type"] == 0)
        tc = type_canon(t)
        btype = tc[b["type"]] if t >= 2 else 0
        seen_types.setdefault((t, m, btype), []).append(bi)
        ct = canon_table(t, m)
        index = {}
        for i, fc in enumerate(b["flags"]):
            assert 0 <= fc < (1 << Es), "flag code out of range"
            root = fc & ((1 << Et) - 1)
            assert (tc[root] if t >= 2 else 0) == btype, "flag %d of block %d has the wrong type" % (i, bi)
            c = ct[fc]
            assert c not in index, "block %d lists one flag class twice" % bi
            index[c] = i
        table = []
        for raw in range(1 << Es):
            table.append(index.get(ct[raw], -1))
        all_classes = {ct[raw] for raw in range(1 << Es)
                       if (tc[raw & ((1 << Et) - 1)] if t >= 2 else 0) == btype}
        report.append("block %2d: (t,m)=(%d,%d) type %d d=%d h=%d covers %d of %d classes"
                      % (bi, t, m, b["type"], d, b["h"], len(index), len(all_classes)))
        typetab = [1 if (tc[c] if t >= 2 else 0) == btype else 0 for c in range(1 << Et)] if t >= 2 else [1]
        L = b["L"]
        Q = [[0] * d for _ in range(d)]
        for row in L:
            assert len(row) == d
            nz = [(i, v) for i, v in enumerate(row) if v]
            for i, vi in nz:
                for j, vj in nz:
                    Q[i][j] += vi * vj
        dQ = math.comb(n, t) * math.comb(n - t, m) * math.comb(n - t - m, m)
        dvals.append(dQ)
        b.update(Q=Q, table=table, typetab=typetab, dQ=dQ)
    dup = {key: v for key, v in seen_types.items() if len(v) > 1}
    report.append("blocks sharing a (t,m,type): %s" % (dup or "none"))
    LCM = math.comb(n, k)
    for dq in dvals:
        LCM = LCM * dq // math.gcd(LCM, dq)
    D2 = D * D
    wK = LCM // math.comb(n, k) * D2
    num = C["bn"] * LCM * D2
    # The left side is an integer, so "left >= num / b_den" is exactly
    # "left >= ceil(num / b_den)".
    T = -(-num // C["bd"])
    # int128 headroom: |S_b| <= dQ * max|Q|, times w_b
    worst = math.comb(n, k) * wK + sum(b["dQ"] * max(abs(x) for r in b["Q"] for x in r) * (LCM // b["dQ"]) for b in C["blocks"])
    assert worst < 2 ** 125, "int128 headroom"
    with open(out, "w") as fh:
        fh.write("%d %d %d\n%d\n%d\n%d\n" % (n, k, C["B"], wK, T, LCM * D2))
        for b in C["blocks"]:
            fh.write("%d %d %d %d\n" % (b["t"], b["m"], b["d"], LCM // b["dQ"]))
            fh.write(" ".join(map(str, b["typetab"])) + "\n")
            fh.write(" ".join(map(str, b["table"])) + "\n")
            for r in b["Q"]:
                fh.write(" ".join(map(str, r)) + "\n")
    print("certificate %s: n=%d k=%d D=%d B=%d b=%d/%d mode=%d" % (cert, n, k, D, C["B"], C["bn"], C["bd"], C["mode"]))
    print("factor rows: %d" % sum(b["h"] for b in C["blocks"]))
    print("d_Q values: %s  C(n,k)=%d  LCM=%d" % (sorted(set(dvals)), math.comb(n, k), LCM))
    with open(out + ".meta", "w") as fh:
        fh.write("%d %d %d %d\n" % (C["bn"], C["bd"], LCM * D2, T))
    print("int128 worst-case magnitude: 2^%.1f" % math.log2(worst))
    print("\n".join(report))


if __name__ == "__main__":
    main()
