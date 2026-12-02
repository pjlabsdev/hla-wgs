#!/usr/bin/env python3
"""Convert each tool's output into eval/<tool>/<sample>.conf.tsv (gene, slot, allele) following the
rules written in PROTOKOLL.md (1 Dec 2026, 23:45/23:50) before any scoring.
Usage: conv.py SAMPLE...   (only samples whose five tools are finished)"""
import csv, glob, os, subprocess, sys, collections

import os as _o; V = _o.environ.get('VBASE', '/Volumes/ExtremeSSD/hla-vergleich')
H = V + '/tools/hisatgenotype'; HE = V + '/envs/hisatgenotype'
GENES = ['A', 'B', 'C', 'DRB1', 'DQA1', 'DQB1', 'DPA1', 'DPB1']

def write(tool, s, calls):
    d = f'{V}/eval/{tool}'; os.makedirs(d, exist_ok=True)
    with open(f'{d}/{s}.conf.tsv', 'w') as f:
        f.write('gene\tslot\tallele\n')
        for g in GENES:
            if g in calls:
                a1, a2 = calls[g]
                f.write(f'{g}\t1\t{a1}\n{g}\t2\t{a2}\n')

def strip(a):
    return a.replace('HLA-', '').strip()

def hlawgs(s):
    c = {}
    for r in csv.DictReader(open(f'{V}/out/hla-wgs/{s}/{s}.tsv'), delimiter='\t'):
        if r['gene'] in GENES:
            c[r['gene']] = [r['allele1'], r['allele2']]
    return c

T1K_LISTS = []   # (sample, gene, field) where T1K wrote more than one allele

def t1k(s, first=True):
    """pj's decision of 2 Dec 2026, 07:44: first listed allele (first=True). first=False keeps the
    discarded variant (field as written)."""
    c = {}
    for l in open(f'{V}/out/t1k/{s}/{s}_genotype.tsv'):
        f = l.rstrip('\n').split('\t'); g = strip(f[0])
        if g not in GENES: continue
        a1 = strip(f[2]); a2 = strip(f[5]) if len(f) > 5 and f[5] != '.' else a1
        if a1 in ('.', ''): continue
        if first:
            for x in (a1, a2):
                if ',' in x: T1K_LISTS.append((s, g, x))
            a1, a2 = a1.split(',')[0], a2.split(',')[0]
        c[g] = [a1, a2]
    return c

def optitype(s):
    r = list(csv.DictReader(open(glob.glob(f'{V}/out/optitype/{s}/*_result.tsv')[0]), delimiter='\t'))[0]
    return {g: [r[g + '1'], r[g + '2']] for g in 'ABC' if r.get(g + '1')}

def hisat(s, analysis):
    """analysis 'Allele splitting' = the written rule (parser, score >= 0.2, first two entries);
    'EM' = alternative reported separately (see PROTOKOLL.md note of 2 Dec)."""
    out = f'{V}/eval/tmp/{s}.hisat.csv'
    if not os.path.exists(out):
        subprocess.run([HE + '/bin/python', H + '/hisatgenotype_toolkit', 'parse-results', '--in-dir',
                        f'{V}/out/hisatgenotype/{s}', '--csv', '--output-file', out],
                       env=dict(os.environ, PATH=f'{H}:{HE}/bin:' + os.environ['PATH'],
                                PYTHONPATH=H + '/hisatgenotype_modules'),
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    rows = list(csv.reader(open(out), delimiter='\t'))
    c = {}
    for k, v in zip(rows[0], rows[1]):
        if not k.startswith(analysis + ': '): continue
        g = k.split(': ', 1)[1]
        if g not in GENES or not v: continue
        names = [x.split(' (')[0].split(' - ')[0].strip() for x in v.split(',') if x.strip()]
        if not names: continue
        c[g] = [names[0], names[1] if len(names) > 1 else names[0]]
    return c

def kourami(s):
    seen = collections.defaultdict(list)
    for l in open(f'{V}/out/kourami/{s}/{s}.result'):
        a = l.split('\t')[0].strip()
        if a: seen[a.split('*')[0]].append(a)
    return {g: v[:2] for g, v in seen.items() if g in GENES and len(v) >= 2}

for s in sys.argv[1:]:
    write('hla-wgs', s, hlawgs(s))
    write('t1k', s, t1k(s, first=True))                       # decided 2 Dec 07:44
    write('t1k-verworfen-wie-geschrieben', s, t1k(s, first=False))
    write('optitype', s, optitype(s))
    write('hisatgenotype', s, hisat(s, 'EM'))                  # decided 2 Dec 07:44
    write('hisatgenotype-verworfen-allele-splitting', s, hisat(s, 'Allele splitting'))
    write('kourami', s, kourami(s))
with open(f'{V}/eval/t1k_lists.tsv', 'w') as f:
    f.write('sample\tgene\tt1k_field\n')
    for r in T1K_LISTS: f.write('\t'.join(r) + '\n')
print(f'T1K fields with more than one allele: {len(T1K_LISTS)}')
