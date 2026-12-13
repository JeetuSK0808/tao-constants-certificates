"""align.py: recover the claimant's naming (graph order, type order, flag order) for the N=7 blocks.

data/n7_flag_tables.txt (from the claimant's repository) lists, per block and graph, the sparse
symmetrised flag-pair counts A_{b,g}[i][j] (i<=j; i<j entries sum both orders), in their own graph,
type and flag numbering. It is read here as plain integers and used ONLY to find the relabelling:
  pi    : their graph index -> our class representative
  tmap  : their block -> our block (type)
  sigma : their flag id -> our flag id, per block
by colour refinement on the joint structure, then checked by exact equality of OUR recomputed counts
(check7.graph_counts) with theirs on every graph and block. The certificate check itself (check7.py
--align) uses only our own counts; the relabelling is just naming, so it cannot make a false
certificate pass.  Usage: align.py reps7.txt n7_flag_tables.txt out.json
"""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check7 as C

CONV = 'row,lsb,min,edge'


def sym(d):
    out = {}
    for (i, j), n in d.items():
        k = (i, j) if i <= j else (j, i)
        out[k] = out.get(k, 0) + n
    return out


def parse_table(fn):
    blocks = []   # (t, tau, nf, denom, {g: {(i,j): c}})
    ng = None
    for line in open(fn):
        w = line.split()
        if not w:
            continue
        if w[0] == 'NG':
            ng = int(w[1])
        elif w[0] == 'BLOCK':
            blocks.append((int(w[1]), int(w[2]), int(w[3]), int(w[4]), {}))
        elif w[0] == 'G':
            g, nnz = int(w[1]), int(w[2])
            v = list(map(int, w[3:]))
            assert len(v) == 3 * nnz
            d = {}
            for k in range(nnz):
                i, j, c = v[3 * k:3 * k + 3]
                assert 0 <= i <= j < blocks[-1][2] and c > 0 and (i, j) not in d
                d[(i, j)] = c
            assert g not in blocks[-1][4]
            blocks[-1][4][g] = d
        elif w[0] == 'END':
            break
        else:
            raise SystemExit('unexpected line: ' + line[:80])
    return ng, blocks


def relabel(cols):
    keys = sorted(set(cols.values()))
    idx = {k: n for n, k in enumerate(keys)}
    return {x: idx[c] for x, c in cols.items()}, len(keys)


def refine(gcol, fcol, data):
    """data: {gnode: {(fi, fj): c}} with fnodes fi, fj. Joint colour refinement until stable."""
    ng_prev = nf_prev = -1
    while True:
        fs = {f: [] for f in fcol}
        for g, d in data.items():
            for (a, b), c in d.items():
                if a == b:
                    fs[a].append((gcol[g], fcol[a], c, 1))
                else:
                    fs[a].append((gcol[g], fcol[b], c, 0))
                    fs[b].append((gcol[g], fcol[a], c, 0))
        fcol, nf = relabel({f: (fcol[f], tuple(sorted(v))) for f, v in fs.items()})
        gs = {}
        for g, d in data.items():
            gs[g] = (gcol[g], tuple(sorted((min(fcol[a], fcol[b]), max(fcol[a], fcol[b]), c, int(a == b)) for (a, b), c in d.items())))
        for g in gcol:
            gs.setdefault(g, (gcol[g], ()))
        gcol, ngc = relabel(gs)
        if (ngc, nf) == (ng_prev, nf_prev):
            return gcol, fcol
        ng_prev, nf_prev = ngc, nf


def match(col, side_a, side_b):
    """Bijection side_a -> side_b by equal colour; None if some class is not 1:1."""
    by = {}
    for x, c in col.items():
        by.setdefault(c, ([], []))[0 if x[0] == side_a else 1].append(x)
    m = {}
    amb = []
    for c, (A, B) in by.items():
        if len(A) != len(B):
            return None, None
        if len(A) == 1:
            m[A[0]] = B[0]
        else:
            amb.append((A, B))
    return m, amb


def solve(gcol, fcol, data, check):
    gcol, fcol = refine(gcol, fcol, data)
    gm, gamb = match(gcol, 'm', 't')
    fm, famb = match(fcol, 'm', 't')
    if gm is None or fm is None:
        return None
    if not gamb and not famb:
        return (gm, fm) if check(gm, fm) else None
    # individualise one pair from the first ambiguous class and recurse
    A, B = (gamb or famb)[0]
    cols = gcol if gamb else fcol
    top = max(list(gcol.values()) + list(fcol.values())) + 1
    for b in B:
        c2 = dict(cols)
        c2[A[0]] = top
        c2[b] = top
        r = solve(c2, fcol, data, check) if gamb else solve(gcol, c2, data, check)
        if r:
            return r
    return None


def main():
    reps = [int(x) for x in open(sys.argv[1]).read().split()]
    ng, tb = parse_table(sys.argv[2])
    assert ng == len(reps) == 1044 and len(tb) == 39
    cv = C.Conv(CONV)
    blocks, typecode, flagid = C.setup(cv)
    mine = [dict() for _ in blocks]          # block -> {graph index: sym counts}
    for gi, code in enumerate(reps):
        cnt, _ = C.graph_counts(code, typecode, flagid)
        for b, d in cnt.items():
            mine[b][gi] = sym(d)
    # phase 1: the single t=1 block, individualising their graph 0 = our edgeless graph (code 0)
    assert tb[0][:2] == (1, 0) and blocks[0] == (1, 0)
    data = {('m', g): {(('m', i), ('m', j)): c for (i, j), c in d.items()} for g, d in mine[0].items()}
    data.update({('t', g): {(('t', i), ('t', j)): c for (i, j), c in d.items()} for g, d in tb[0][4].items()})
    gcol = {('m', g): 0 for g in range(1044)}
    gcol.update({('t', g): 0 for g in range(1044)})
    g0 = reps.index(0)
    gcol[('m', g0)] = gcol[('t', 0)] = 1
    fcol = {(s, i): 0 for s in 'mt' for i in range(20)}

    def check1(gm, fm):
        s = {i: fm[('m', i)][1] for i in range(20)}
        for g in range(1044):
            h = gm[('m', g)][1]
            d = mine[0].get(g, {})
            e = tb[0][4].get(h, {})
            if {tuple(sorted((s[i], s[j]))): c for (i, j), c in d.items()} != e:
                return False
        return True
    r = solve(gcol, fcol, data, check1)
    assert r, 'no alignment for the t=1 block'
    gm, fm = r
    pi_m2t = {g: gm[('m', g)][1] for g in range(1044)}
    pi_t2m = {h: g for g, h in pi_m2t.items()}
    assert len(pi_t2m) == 1044
    out = {'conv': CONV, 'their_graph_of_ours': [pi_m2t[g] for g in range(1044)], 'blocks': []}
    used = set()
    # phase 2: every block (including t=1 again), graphs now identified
    for tb_i, (t, tau, nf, denom, gd) in enumerate(tb):
        sup = {pi_t2m[h] for h in gd}
        cands = [b for b in range(len(blocks)) if blocks[b][0] == t and b not in used and set(mine[b]) == sup]
        found = None
        for b in cands:
            data = {('m', g): {(('m', i), ('m', j)): c for (i, j), c in d.items()} for g, d in mine[b].items()}
            data.update({('t', pi_t2m[h]): {(('t', i), ('t', j)): c for (i, j), c in d.items()} for h, d in gd.items()})
            # graphs identified: same colour for ours and theirs
            gcol = {(s, g): g for s in 'mt' for g in sup}
            fcol = {(s, i): 0 for s in 'mt' for i in range(nf)}

            def checkb(gm2, fm2, b=b):
                s = {i: fm2[('m', i)][1] for i in range(nf)}
                if any(gm2[('m', g)][1] != g for g in sup):
                    return False
                for h, e in gd.items():
                    d = mine[b][pi_t2m[h]]
                    if {tuple(sorted((s[i], s[j]))): c for (i, j), c in d.items()} != e:
                        return False
                return True
            r = solve(gcol, fcol, data, checkb)
            if r:
                found = (b, [None] * nf)
                for i in range(nf):
                    found[1][r[1][('m', i)][1]] = i     # their flag id -> our flag id
                break
        assert found, 'no alignment for block %d (t=%d tau=%d), candidates %s' % (tb_i, t, tau, cands)
        used.add(found[0])
        out['blocks'].append({'t': t, 'tau': tau, 'our_block': found[0], 'our_flag_of_theirs': found[1],
                              'graphs': len(gd), 'candidates_same_support': len(cands)})
    json.dump(out, open(sys.argv[3], 'w'))
    print('aligned all %d blocks; graphs with each block present match theirs exactly under the relabelling' % len(tb))
    print('their graph 0 = our class code %d; t=1 flags permuted %s' % (reps[out['their_graph_of_ours'].index(0)], out['blocks'][0]['our_flag_of_theirs']))
    print('total (graph, block) incidences: ours %d, theirs %d' % (sum(len(m) for m in mine), sum(len(x[4]) for x in tb)))


if __name__ == '__main__':
    main()
