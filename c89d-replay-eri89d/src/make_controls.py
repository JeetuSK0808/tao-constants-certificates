"""make_controls.py: write perturbed copies for the negative controls (into work/controls/).
  colour   : alignment with red = non-edge (objective colours swapped)
  swap     : alignment with two flags of one t=5 block exchanged (a wrong naming)
  scale    : certificate with one t=5 block's R scaled by 101/100 (Q by 1.0201), exact integers
  raise    : certificate with L raised by 10^-30
Usage: make_controls.py alignment.json cert.json outdir"""
import sys, json, os, copy
from fractions import Fraction as Fr
al, ce, od = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(od, exist_ok=True)
a = json.load(open(al))
a2 = copy.deepcopy(a); a2['conv'] = a['conv'].rsplit(',', 1)[0] + ',nonedge'
json.dump(a2, open(os.path.join(od, 'align_colour.json'), 'w'))
a3 = copy.deepcopy(a); k = 5; p = a3['blocks'][k]['our_flag_of_theirs']; p[1], p[2] = p[2], p[1]
json.dump(a3, open(os.path.join(od, 'align_swap.json'), 'w'))
c = json.load(open(ce))
c2 = copy.deepcopy(c)
R = c2['blocks'][k]['R']
c2['blocks'][k]['R'] = [[x * 101 for x in row] for row in R]
c2['D_FAC'] = c['D_FAC'] * 100     # R/D scaled by 101/100 exactly
c2['blocks'] = [b if i == k else dict(b, R=[[x * 100 for x in row] for row in b['R']]) for i, b in enumerate(c2['blocks'])]
json.dump(c2, open(os.path.join(od, 'cert_scale.json'), 'w'))
c3 = copy.deepcopy(c); L = Fr(int(c['cert_num']), int(c['cert_den'])) + Fr(1, 10**30)
c3['cert_num'], c3['cert_den'] = str(L.numerator), str(L.denominator)
json.dump(c3, open(os.path.join(od, 'cert_raise.json'), 'w'))
print('controls written for block', k, (a['blocks'][k]['t'], a['blocks'][k]['tau']))
