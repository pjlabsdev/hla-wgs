#!/usr/bin/env python3
"""Final evaluation, samples 1-20 (1-14 SSD, 15-20 internal), rules of PROTOKOLL.md (decided 2 Dec 07:44):
HISAT-genotype EM first two, T1K first allele, Kourami G groups (G level + marked 3-field reading),
HISAT-genotype HG00408: attempt 3 if it finished (exit 0), else failure.
hla-wgs is scored twice: (a) best candidate (column allele), (b) released calls only (safe_call, as many
fields as hla-wgs releases), with release rate per field level. Wilson 95 % intervals.
Writes eval/score_final_20.txt and eval/score_final_20.tsv."""
import collections, csv, itertools, math, os, statistics as st, subprocess, sys

I = os.path.expanduser('~/hla-vergleich-intern'); S = '/Volumes/ExtremeSSD/hla-vergleich'
GENES = ['A', 'B', 'C', 'DRB1', 'DQA1', 'DQB1', 'DPA1', 'DPB1']
SAMPLES = open(S + '/data/samples_check30.txt').read().split()[:20]
sys.path.insert(0, I + '/eval')

def nf(a): return len(a.split('*', 1)[1].rstrip('GNLSQ').split(':')) if '*' in a else 0
def cut(a, k): g, r = a.split('*', 1); return g + '*' + ':'.join(r.split(':')[:k])
def wilson(k, n):
    if n == 0: return (float('nan'), float('nan'))
    z = 1.96; p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (100 * (c - h), 100 * (c + h))

truth = collections.defaultdict(dict)
dist = {}   # differences between the assembled haplotype and its nearest database allele
# EXACT4=1: a four-field name is right only if the haplotype is identical to that database allele
EXACT4 = os.environ.get('EXACT4') == '1'
for l in open(S + '/data/truth4.tsv'):
    r = l.rstrip('\n').split('\t')
    if len(r) < 5 or r[2] == '_done' or r[3] == '-': continue
    truth[(r[0], r[2])][r[1]] = [x for x in r[4].split(',') if x]
    dist[(r[0], r[2], r[1])] = int(r[3])

gmap, gnames = {}, set()
for l in open(S + '/data/hla_nom_g_3.66.txt'):
    if l.startswith('#'): continue
    f = l.strip().split(';')
    if len(f) < 3 or not f[2]: continue
    G = f[0] + f[2]; gnames.add(G)
    for a in f[1].split('/'): gmap[f[0] + a] = G
def gof(a):
    if a.endswith('G'): return a if a in gnames else '?' + a
    a = a.rstrip('NLSQ')
    if a in gmap: return gmap[a]
    c = {G for x, G in gmap.items() if x.startswith(a + ':')}
    if len(c) == 1: return c.pop()
    if not c: return cut(a, 3) if nf(a) >= 3 else None
    return None

def calls_for(tool, s):
    base = I if os.path.exists(f'{I}/eval/{tool}/{s}.conf.tsv') else S
    p = f'{base}/eval/{tool}/{s}.conf.tsv'
    c = collections.defaultdict(list)
    if os.path.exists(p):
        for l in list(open(p))[1:]:
            g, _, a = l.rstrip('\n').split('\t')[:3]; c[g].append(a)
    return c

def hlawgs_released(s):
    for base in (I, S):
        p = f'{base}/out/hla-wgs/{s}/{s}.conf.tsv'
        if os.path.exists(p):
            c = collections.defaultdict(list)
            for l in list(open(p))[1:]:
                r = l.rstrip('\n').split('\t'); c[r[0]].append(r[3])
            return c
    return {}

def score(tool, getcalls, released=False):
    st_ = collections.defaultdict(collections.Counter); bad = []
    for s in SAMPLES:
        calls = getcalls(s)
        for g in GENES:
            th = truth.get((s, g), {}); hh = sorted(th)
            if not hh: continue
            c = list(calls.get(g, []))
            e = st_[g]; e['expected'] += len(hh)
            if len(c) == 1 and len(hh) == 2: c = c * 2
            if not c or any(x in ('-', '') for x in c): e['not_covered'] += len(hh); continue
            if len(c) != len(hh): e['count_mismatch'] += len(hh); continue
            for k in [1, 2, 3, 4, 'G']:
                def ok(n, h, exact=EXACT4):
                    names = th[h]
                    if k == 'G':
                        cg = gof(n); tg = {gof(x) for x in names} - {None}
                        if cg is None or not tg: return None
                        if cg.startswith('?'): return 'oldG'
                        return cg in tg
                    if tool == 'kourami' and k == 4: return None
                    nn = n[:-1] if n.endswith('G') else n
                    if nf(nn) < k:
                        if released: return 'held'          # hla-wgs did not release k fields
                        return False if k <= 2 else None
                    deep = [x for x in names if nf(x) >= k]
                    if not deep: return None
                    if exact and k == 4 and dist[(s, g, h)] > 0: return False
                    return any(cut(x, k) == cut(nn, k) for x in deep)
                best, bs = None, -1
                for pm in itertools.permutations(range(len(c))):
                    v = sum(1 for i, h in zip(pm, hh) if ok(c[i], h, False) is True)   # pairing by name
                    if v > bs: bs, best = v, pm
                for i, h in zip(best, hh):
                    o = ok(c[i], h)
                    if o is None: e[f'unjudged{k}'] += 1
                    elif o == 'held': e[f'held{k}'] += 1
                    elif o == 'oldG': e['oldG'] += 1
                    else:
                        e[f'n{k}'] += 1; e[f'ok{k}'] += bool(o)
                        if not o: bad.append((k, s, g, c[i], th[h][:3] + ([f'd={dist[(s, g, h)]}'] if EXACT4 and k == 4 else [])))
    return st_, bad

def hisat_calls(s):
    c = calls_for('hisatgenotype', s)
    if s == 'HG00408':
        p = f'{I}/out/hisatgenotype/HG00408/.done'
        if not os.path.exists(p): return {}
    return c

def conv_hg00408():
    if os.path.exists(f'{I}/out/hisatgenotype/HG00408/.done'):
        subprocess.run(['python3', '-I', I + '/eval/conv.py', 'HG00408'], env=dict(os.environ, VBASE=I),
                       stdout=subprocess.DEVNULL, check=False)

# conv_hg00408()  (HG00408 HISAT converted separately from attempt 3)
variants = [
    ('hla-wgs (bester Kandidat)', 'hla-wgs', lambda s: calls_for('hla-wgs', s), False),
    ('hla-wgs (nur freigegeben)', 'hla-wgs', hlawgs_released, True),
    ('T1K', 't1k', lambda s: calls_for('t1k', s), False),
    ('OptiType', 'optitype', lambda s: calls_for('optitype', s), False),
    ('HISAT-genotype', 'hisatgenotype', hisat_calls, False),
    ('Kourami', 'kourami', lambda s: calls_for('kourami', s), False),
]
txt = [f'# Endauswertung 20 Proben (1-14 SSD, 15-20 intern), Stand {subprocess.getoutput("date +%F_%T")}']
tsv = ['variant\tgene\texpected\tnot_covered\tlevel\tright\tscored\tpct\twilson_lo\twilson_hi\treleased_or_unjudged']
for name, tool, fn, rel in variants:
    stt, bad = score(tool, fn, rel)
    tot = collections.Counter()
    for g in GENES: tot.update(stt[g])
    txt.append(f'\n## {name}')
    txt.append(f'erwartet {tot["expected"]}, nicht abgedeckt {tot["not_covered"]}')
    for k in [1, 2, 3, 4, 'G']:
        n, ok = tot[f'n{k}'], tot[f'ok{k}']; lo, hi = wilson(ok, n)
        extra = f', nicht freigegeben {tot[f"held{k}"]} (Freigaberate {100*n/(n+tot[f"held{k}"]):.1f} %)' if rel and (n + tot[f"held{k}"]) else ''
        txt.append(f'  {k} Felder: {ok}/{n} = {100*ok/n if n else float("nan"):.1f} % [{lo:.1f}–{hi:.1f}], falsch {n-ok}, nicht bewertbar {tot[f"unjudged{k}"]}{extra}')
    for g in GENES:
        e = stt[g]
        for k in [1, 2, 3, 4, 'G']:
            n, ok = e[f'n{k}'], e[f'ok{k}']; lo, hi = wilson(ok, n)
            tsv.append(f'{name}\t{g}\t{e["expected"]}\t{e["not_covered"]}\t{k}\t{ok}\t{n}\t{100*ok/n if n else float("nan"):.1f}\t{lo:.1f}\t{hi:.1f}\t{e[f"held{k}"] if rel else e[f"unjudged{k}"]}')
    for b in bad: txt.append(f'  # falsch {b[0]} {b[1]} {b[2]} Ruf {b[3]} Wahrheit {b[4]}')

# times
def times(path, samples):
    d = collections.defaultdict(list); ks = collections.defaultdict(lambda: [0.0, 0.0, 0])
    for r in csv.DictReader(open(path), delimiter='\t'):
        if r['sample'] not in samples or r['step'] not in ('type', 'preprocess'): continue
        if r['tool'] == 'hisatgenotype' and r['sample'] == 'HG00408' and path.startswith(S): continue
        try: w = float(r['wall_s']); m = int(r['max_rss_bytes']) / 1e9
        except ValueError: continue
        d[(r['tool'], r['step'])].append((w, m))
        if r['tool'] == 'kourami': x = ks[r['sample']]; x[0] += w; x[1] = max(x[1], m); x[2] += 1
    out = []
    for (t, stp), v in sorted(d.items()):
        out.append(f'  {t} {stp}: n={len(v)} Median Wandzeit {st.median(a for a, _ in v):.1f} s, Median Spitzen-RAM {st.median(b for _, b in v):.2f} GB')
    full = [v for v in ks.values() if v[2] == 2]
    if full: out.append(f'  kourami gesamt: n={len(full)} Median {st.median(v[0] for v in full):.1f} s, Spitzen-RAM {st.median(v[1] for v in full):.2f} GB')
    return out
txt.append('\n## Zeiten intern, Proben 15-20'); txt += times(I + '/times.tsv', set(SAMPLES[14:20])); txt.append('\n## HISAT-genotype HG00408 Versuch 3 (intern)'); txt += times(I + '/times.tsv', {'HG00408'})
txt.append('\n## Zeiten SSD, Proben 1-14 (USB 2)'); txt += times(S + '/times.tsv', set(SAMPLES[:14]))
open(I + '/eval/score_final_20' + ('_exact4' if EXACT4 else '') + '.txt', 'w').write('\n'.join(txt) + '\n')
open(I + '/eval/score_final_20' + ('_exact4' if EXACT4 else '') + '.tsv', 'w').write('\n'.join(tsv) + '\n')
print('\n'.join(t for t in txt if not t.startswith('  # falsch')))
