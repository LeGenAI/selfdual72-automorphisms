"""Per-class stage counts: engine (final --no-orderly --no-rot) versus the independent program."""
import json, re, glob, sys
order_file, eng_dir, ind_logs = sys.argv[1], sys.argv[2], sys.argv[3:]
order = json.load(open(order_file))
eng = {}
for f in glob.glob(f'{eng_dir}/log_*.txt'):
    i = int(re.search(r'log_(\d+)\.txt', f).group(1))
    m = re.search(r'isotropic (\d+), admissible (\d+), non-orderly (\d+), dual_ok (\d+), L with some arrangement (\d+), '
                  r'arrangements passing all inequalities (\d+), d16 (\d+), forced (\d+)', open(f).read())
    eng[order[i]] = tuple(int(m.group(k)) for k in (1, 2, 4, 6, 8))
ind = {}
for f in ind_logs:
    for l in open(f):
        t = l.split()
        if 'isotropic' not in t: continue
        ind[int(t[0])] = tuple(int(t[t.index(k) + 1]) for k in ('isotropic', 'admissible', 'dual_ok', 'arrangements_passing', 'forced'))
common = sorted(set(eng) & set(ind))
diff = [(c, eng[c], ind[c]) for c in common if eng[c] != ind[c]]
tot_e = [sum(eng[c][k] for c in common) for k in range(5)]
print(f"classes compared: {len(common)} (engine {len(eng)}, independent {len(ind)}); classes with any difference: {len(diff)}")
print("totals (isotropic, admissible, (N3), (N4) pairs, forced):", tot_e)
for d in diff[:10]: print("DIFF", d)
