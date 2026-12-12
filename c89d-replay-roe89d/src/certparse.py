"""certparse.py: read a flag-algebra certificate in the format of PROOF.md (Pinho, c89c round 2 and round 3).
Header: n k D B b_num b_den mode. mode 0 or 1: every block header is "t m type d h" with that root mode, colour 0.
mode -2: every block header is "t m type d h root_mode colour". Then a line of d flag codes and h rows of d integers."""
import gzip, lzma


def tokens(path):
    op = gzip.open if path.endswith('.gz') else lzma.open if path.endswith('.xz') else open
    with op(path, 'rt') as fh:
        for line in fh:
            for tok in line.split():
                yield int(tok)


def parse(path):
    it = tokens(path)
    n, k, D, B, bn, bd, mode = (next(it) for _ in range(7))
    blocks = []
    for _ in range(B):
        t, m, typ, d, h = (next(it) for _ in range(5))
        if mode == -2:
            rm, col = next(it), next(it)
        else:
            rm, col = mode, 0
        flags = [next(it) for _ in range(d)]
        L = [[next(it) for _ in range(d)] for _ in range(h)]
        blocks.append(dict(t=t, m=m, type=typ, d=d, h=h, mode=rm, colour=col, flags=flags, L=L))
    assert next(it, None) is None, 'trailing tokens'
    return dict(n=n, k=k, D=D, B=B, bn=bn, bd=bd, mode=mode, blocks=blocks)
