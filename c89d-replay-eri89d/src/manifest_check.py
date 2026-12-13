"""manifest_check.py: compare our SHA-256 of each downloaded file with the claimant's verification_manifest.json."""
import sys, json, hashlib, os
root = sys.argv[1]
m = json.load(open(os.path.join(root, 'certificates', 'verification_manifest.json')))['sha256']
bad = 0
for k, v in sorted(m.items()):
    p = os.path.join(root, k.split('/', 1)[1] if k.startswith('data/') else k)
    if not os.path.exists(p):
        print('not downloaded (not used): %s' % k)
        continue
    h = hashlib.sha256(open(p, 'rb').read()).hexdigest()
    print('%s %s' % ('match   ' if h == v else 'MISMATCH', k))
    bad += h != v
sys.exit(1 if bad else 0)
