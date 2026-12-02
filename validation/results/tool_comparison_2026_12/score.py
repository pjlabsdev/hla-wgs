#!/usr/bin/env python3
"""Score eval/<tool>/<sample>.conf.tsv against data/truth4.tsv for 8 genes.
Field levels 1-4 use the matching rule of hla-wgs-validate eval23 (a truth haplotype lists the
nearest names; a call is right at k fields if it agrees in the first k fields with one of the names
that have >= k fields; if no name has k fields the haplotype is not judged at k -> counted as
'unjudged', not as right). Pairing per gene: the assignment of the two calls to the two haplotypes
with the most matches. G level: names mapped with data/hla_nom_g_3.66.txt (PROTOKOLL.md, 23:50).
Usage: score.py TOOL SAMPLE..."""
import itertools, os, sys, collections

import os as _o; V = _o.environ.get('VBASE', '/Volumes/ExtremeSSD/hla-vergleich')
GENES = ['A', 'B', 'C', 'DRB1', 'DQA1', 'DQB1', 'DPA1', 'DPB1']

def nf(a): return len(a.split('*', 1)[1].rstrip('GNLSQ').split(':')) if '*' in a else 0
def cut(a, k):
    g, r = a.split('*', 1); return g + '*' + ':'.join(r.split(':')[:k])

truth = collections.defaultdict(dict)
for l in open(V + '/data/truth4.tsv'):
    r = l.rstrip('\n').split('\t')
    if len(r) < 5 or r[2] == '_done' or r[3] == '-': continue
    truth[(r[0], r[2])][r[1]] = [x for x in r[4].split(',') if x]

# G groups of 3.66: allele (as listed) -> G name; 3-field prefixes -> G name
gmap, gnames = {}, set()
for l in open(V + '/data/hla_nom_g_3.66.txt'):
    if l.startswith('#'): continue
    f = l.strip().split(';')
    if len(f) < 3 or not f[2]: continue
    g = f[0]; G = g + f[2]; gnames.add(G)
    for a in f[1].split('/'):
        gmap[g + a] = G
def gof(a):
    """G group of an allele name (3.66); None if it cannot be decided uniquely"""
    a = a.rstrip('NLSQ') if not a.endswith('G') else a
    if a.endswith('G'): return a if a in gnames else ('?' + a)
    if a in gmap: return gmap[a]
    cands = {G for x, G in gmap.items() if x == a or x.startswith(a + ':')}
    if len(cands) == 1: return cands.pop()
    if not cands:  # allele outside any G group: its own 3-field name
        return cut(a, 3) if nf(a) >= 3 else None
    return None

tool = sys.argv[1]; samples = sys.argv[2:]
st = collections.defaultdict(collections.Counter); bad = []
for s in samples:
    p = f'{V}/eval/{tool}/{s}.conf.tsv'
    calls = collections.defaultdict(list)
    if os.path.exists(p):
        for l in list(open(p))[1:]:
            g, _, a = l.rstrip('\n').split('\t')[:3]; calls[g].append(a)
    for g in GENES:
        th = truth.get((s, g), {})
        hh = sorted(th)
        if not hh: continue
        c = calls.get(g, [])
        if len(c) == 1 and len(hh) == 2: c = [c[0], c[0]]
        e = st[g]
        if not c or any(x == '-' for x in c):
            e['not_covered'] += len(hh); continue
        if len(c) != len(hh):
            e['count_mismatch'] += len(hh); continue
        kour = tool == 'kourami'
        for k in [1, 2, 3, 4, 'G']:
            def ok(n, h):
                names = th[h]
                if k == 'G':
                    cg = gof(n); tg = {gof(x) for x in names} - {None}
                    if cg is None or not tg: return None
                    if cg.startswith('?'): return 'oldG'
                    return cg in tg
                if kour and k == 4: return None          # G groups are not scored at 4 fields
                nn = n[:-1] if n.endswith('G') else n
                if nf(nn) < k: return False if k <= 2 else None   # call too short at k
                deep = [x for x in names if nf(x) >= k]
                if not deep: return None
                return any(cut(x, k) == cut(nn, k) for x in deep)
            best, bs = None, -1
            for pm in itertools.permutations(range(len(c))):
                v = sum(1 for i, h in zip(pm, hh) if ok(c[i], h) is True)
                if v > bs: bs, best = v, pm
            for i, h in zip(best, hh):
                o = ok(c[i], h)
                if o is None: e[f'unjudged{k}'] += 1
                elif o == 'oldG': e[f'oldG'] += 1; bad.append(f'G-not-in-3.66 {s} {g} {c[i]} {th[h][:3]}')
                else:
                    e[f'n{k}'] += 1; e[f'ok{k}'] += bool(o)
                    if not o: bad.append(f'{k} {s} {g} {c[i]} {th[h][:3]}')
print('gene\texpected\tnot_covered\t' + '\t'.join(f'ok{k}/n{k}' for k in [1, 2, 3, 4, 'G']) + '\tunjudged4\tunjudgedG')
tot = collections.Counter()
for g in GENES:
    e = st[g]; tot.update(e)
    exp = sum(len(truth.get((s, g), {})) for s in samples)
    print(f'{g}\t{exp}\t{e["not_covered"]}\t' + '\t'.join(f'{e[f"ok{k}"]}/{e[f"n{k}"]}' for k in [1, 2, 3, 4, 'G'])
          + f'\t{e["unjudged4"]}\t{e["unjudgedG"]}')
exp = sum(len(truth.get((s, g), {})) for s in samples for g in GENES)
print(f'ALL\t{exp}\t{tot["not_covered"]}\t' + '\t'.join(f'{tot[f"ok{k}"]}/{tot[f"n{k}"]}' for k in [1, 2, 3, 4, 'G'])
      + f'\t{tot["unjudged4"]}\t{tot["unjudgedG"]}')
for b in bad: print('#', b)
