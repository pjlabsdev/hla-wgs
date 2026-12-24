//! Pass 3 (exon-transplant refinement) and the phase check of the prototype
use crate::align::{aligner, map, Preset};
use crate::db::Allele;
use crate::kern;
use crate::names::{diff_level, is_null_like, num_key, two};
use crate::stageb::{Ctx, StageB, BG_EDITS, LAM, TIE};
use crate::stagea::np_sum;
use ahash::{AHashMap, AHashSet};

const MAXCLS: usize = 400;
const NEIGH: usize = 3;
const PH_T: f64 = 3.0;

type Exons = Vec<(u32, Vec<u8>)>;

/// per slot: margins at fields 2/3 and their alternatives
pub type RMarg = AHashMap<usize, ([f64; 2], [String; 2])>;

fn exon_map(al: &[Allele], idx: usize) -> Exons {
    let a = &al[idx];
    let mut ex: Exons = a.exons.clone();
    if let Some(par) = &a.imputed_from {
        if let Some(pa) = al.iter().find(|x| &x.name == par) {
            for (k, v) in &pa.exons {
                if !ex.iter().any(|e| e.0 == *k) {
                    ex.push((*k, v.clone()));
                }
            }
        }
    }
    ex.sort_by_key(|e| e.0);
    ex
}

fn find_from(h: &[u8], n: &[u8], from: usize) -> Option<usize> {
    if n.is_empty() {
        return Some(from.min(h.len()));
    }
    if from > h.len() || h.len() - from < n.len() {
        return None;
    }
    h[from..].windows(n.len()).position(|w| w == n).map(|p| p + from)
}

/// exon number -> (start, end) on the allele's genomic sequence
pub fn exon_pos(al: &[Allele], idx: usize) -> Vec<(u32, usize, usize)> {
    let gs = &al[idx].genomic;
    let mut out = vec![];
    let mut pos = 0;
    for (k, e) in exon_map(al, idx) {
        let j = find_from(gs, &e, pos).or_else(|| find_from(gs, &e, 0));
        if let Some(j) = j {
            out.push((k, j, j + e.len()));
            pos = j + e.len();
        }
    }
    out
}

pub fn transplant(al: &[Allele], backbone: usize, exons: &[(u32, Vec<u8>)]) -> Vec<u8> {
    let mut gs = al[backbone].genomic.clone();
    let pos = exon_pos(al, backbone);
    let mut ks: Vec<&(u32, Vec<u8>)> = exons.iter().collect();
    ks.sort_by(|a, b| b.0.cmp(&a.0));
    for (k, e) in ks {
        if let Some(&(_, a, b)) = pos.iter().find(|p| p.0 == *k) {
            let mut n = gs[..a].to_vec();
            n.extend_from_slice(e);
            n.extend_from_slice(&gs[b..]);
            gs = n;
        }
    }
    gs
}

fn rep_of(al: &[Allele], mem: &[usize]) -> usize {
    let full: Vec<usize> = mem.iter().copied().filter(|&x| !al[x].imputed && !al[x].partial).collect();
    let full = if full.is_empty() { mem.to_vec() } else { full };
    let mut best = full[0];
    for &x in &full[1..] {
        if (is_null_like(&al[x].name), num_key(&al[x].name)) < (is_null_like(&al[best].name), num_key(&al[best].name)) {
            best = x;
        }
    }
    best
}

fn min_row(r: &[f64]) -> f64 {
    r.iter().cloned().fold(f64::INFINITY, f64::min)
}

struct Jn {
    orig: Option<(Vec<u8>, f64, String)>,
    new: Option<(Vec<u8>, f64, String)>,
}

pub fn exon_refine(ctx: &Ctx, g: &str, qnames: &[usize], r: &StageB, rmarg: &mut RMarg, log: &dyn Fn(String)) -> Option<Vec<String>> {
    let al = ctx.al(g);
    let cand = &r.cand;
    let win = [cand[r.pair.0], cand[r.pair.1]];
    let mut near2: Vec<String> = vec![];
    for p in r.near.iter().take(40) {
        for a in [p.0, p.1] {
            let t = two(&al[cand[a]].name);
            if !near2.contains(&t) {
                near2.push(t);
            }
        }
    }
    near2.truncate(8);
    for a in &r.alts {
        if !near2.contains(a) {
            near2.push(a.clone());
        }
    }
    // the common groups of the population data join the candidates (not with HLA_NOFREQ)
    let fr: &[(String, f64)] = if std::env::var("HLA_NOFREQ").map_or(false, |v| v != "0") { &[] } else { ctx.db.freq.get(g).map(|v| v.as_slice()).unwrap_or(&[]) };
    for &w in &win {
        let fam = al[w].name.split('*').nth(1).unwrap().split(':').next().unwrap().to_string();
        let mut common: Vec<&(String, f64)> = fr.iter().filter(|(k, _)| k.split(':').next().unwrap() == fam).collect();
        common.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap());
        let add: Vec<String> = common.iter().take(3).map(|(k, _)| format!("{g}*{k}")).filter(|x| !near2.contains(x)).collect();
        near2.extend(add);
    }
    let near2set: AHashSet<&String> = near2.iter().collect();
    // 2-field group -> exon class -> members (insertion ordered)
    let mut bygrp: AHashMap<String, Vec<(Exons, Vec<usize>)>> = AHashMap::new();
    for (x, a) in al.iter().enumerate() {
        let g2 = two(&a.name);
        if near2set.contains(&g2) {
            let v = bygrp.entry(g2).or_default();
            match v.iter_mut().find(|e| e.0 == a.exons) {
                Some(e) => e.1.push(x),
                None => v.push((a.exons.clone(), vec![x])),
            }
        }
    }
    let exon_neighbours = |w: usize| -> Vec<(Exons, Vec<usize>)> {
        let we = &al[w].exons;
        let mut out: Vec<(Exons, Vec<usize>)> = vec![];
        let mut pos: AHashMap<&Exons, usize> = AHashMap::new();
        for (x, a) in al.iter().enumerate() {
            let mut d = 0usize;
            let mut ok = true;
            for (k, v) in &a.exons {
                match we.iter().find(|e| e.0 == *k) {
                    Some(u) if u.1.len() == v.len() => {
                        d += u.1.iter().zip(v.iter()).filter(|(p, q)| p != q).count();
                        if d > NEIGH {
                            ok = false;
                            break;
                        }
                    }
                    _ => {
                        ok = false;
                        break;
                    }
                }
            }
            if ok {
                match pos.get(&a.exons) {
                    Some(&p) => out[p].1.push(x),
                    None => {
                        pos.insert(&a.exons, out.len());
                        out.push((a.exons.clone(), vec![x]));
                    }
                }
            }
        }
        out
    };
    let slot_classes = |w: usize| -> Vec<(Exons, Vec<usize>)> {
        let own = two(&al[w].name);
        let fam = own.split(':').next().unwrap().to_string();
        let mut order = vec![own.clone()];
        order.extend(near2.iter().filter(|x| **x != own && x.split(':').next().unwrap() == fam).cloned());
        order.extend(near2.iter().filter(|x| x.split(':').next().unwrap() != fam).cloned());
        let mut out: Vec<(Exons, Vec<usize>)> = vec![];
        let mut pos: AHashMap<Exons, usize> = AHashMap::new();
        for (k, m) in exon_neighbours(w) {
            if out.len() < MAXCLS {
                pos.insert(k.clone(), out.len());
                out.push((k, m));
            }
        }
        let empty = vec![];
        for gname in &order {
            let grp = bygrp.get(gname).unwrap_or(&empty);
            if !out.is_empty() && out.len() + grp.len() > MAXCLS + 200 {
                continue;
            }
            for (k, m) in grp {
                let p = match pos.get(k) {
                    Some(&p) => p,
                    None => {
                        pos.insert(k.clone(), out.len());
                        out.push((k.clone(), vec![]));
                        out.len() - 1
                    }
                };
                for &x in m {
                    if !out[p].1.contains(&x) {
                        out[p].1.push(x);
                    }
                }
            }
        }
        out
    };
    let nclasses = slot_classes(win[0]).len();
    // only reads that touch an exon of either winner decide the exon class
    let mut ex_q: AHashSet<usize> = AHashSet::new();
    let mut wset = vec![win[0]];
    if win[1] != win[0] {
        wset.push(win[1]);
    }
    for &w in &wset {
        let a = aligner(&al[w].genomic, Preset::Sr);
        let iv = exon_pos(al, w);
        for &q in qnames {
            let Some(rd) = ctx.reads.get(q) else { continue };
            if ex_q.contains(&q) {
                continue;
            }
            for sq in rd.iter().flatten() {
                if map(&a, sq).iter().any(|h| iv.iter().any(|&(_, s, e)| h.r_st < e as i64 && h.r_en > s as i64)) {
                    ex_q.insert(q);
                    break;
                }
            }
        }
    }
    let qall: Vec<usize> = qnames.to_vec();
    let mut qn: Vec<usize> = qnames.iter().copied().filter(|q| ex_q.contains(q)).collect();
    log(format!("{} exon-refine reads {} classes {}", g, qn.len(), nclasses));
    if qn.is_empty() {
        return None;
    }
    if qn.len() > 4000 {
        qn.sort_by(|a, b| ctx.reads.names[*a].cmp(&ctx.reads.names[*b]));
        let step = (qn.len() / 4000).max(1);
        qn = qn.into_iter().step_by(step).collect();
    }
    let mut names = vec![al[win[0]].name.clone(), al[win[1]].name.clone()];
    let slots: Vec<usize> = if win[0] == win[1] { vec![0] } else { vec![0, 1] };
    let mut jn: Vec<Jn> = vec![Jn { orig: None, new: None }, Jn { orig: None, new: None }];
    let bg = (-LAM * BG_EDITS).exp();
    let keep = |e: &[Vec<f64>], used: &[usize]| -> Vec<bool> { ctx.keep_rows(g, &qall_for_decoy(qnames), e, used) };
    for &sl in &slots {
        let other: Option<&[u8]> = if slots.len() == 2 { Some(&al[win[1 - sl]].genomic) } else { None };
        let mut seqs: Vec<Vec<u8>> = vec![];
        let mut seqpos: AHashMap<Vec<u8>, usize> = AHashMap::new();
        let mut owners: Vec<Vec<usize>> = vec![];
        for (key, members) in slot_classes(win[sl]) {
            let sq = transplant(al, win[sl], &key);
            let p = match seqpos.get(&sq) {
                Some(&p) => p,
                None => {
                    seqpos.insert(sq.clone(), seqs.len());
                    seqs.push(sq);
                    owners.push(vec![]);
                    seqs.len() - 1
                }
            };
            owners[p].extend(members);
        }
        let mut all: Vec<&[u8]> = vec![];
        if let Some(o) = other {
            all.push(o);
        }
        all.extend(seqs.iter().map(|s| s.as_slice()));
        let (e, used) = kern::edit_matrix(ctx.reads, &qn, &all)?;
        let kp = keep(&e, &used);
        let e: Vec<&Vec<f64>> = e.iter().zip(kp.iter()).filter(|x| *x.1).map(|x| x.0).collect();
        let p: Vec<Vec<f64>> = e.iter().map(|r| r.iter().map(|v| (-LAM * v.min(12.0)).exp()).collect()).collect();
        let off = if other.is_some() { 1 } else { 0 };
        let mut best: Option<(f64, usize)> = None;
        let mut allk: Vec<(f64, usize)> = vec![];
        for k in 0..seqs.len() {
            let mem = &owners[k];
            let mut rep = rep_of(al, mem);
            let pr = ctx.pri.name_prior(g, &al[rep].name);
            let ll = if other.is_some() {
                np_sum(p.iter().map(|r| (0.5 * r[0] + 0.5 * r[k + off] + bg).ln())) + pr
            } else {
                np_sum(p.iter().map(|r| (r[k + off] + bg).ln())) + pr
            };
            let has_w = mem.contains(&win[sl]);
            if has_w {
                rep = win[sl];
            }
            allk.push((ll, rep));
            if has_w {
                jn[sl].orig = Some((seqs[k].clone(), pr, al[rep].name.clone()));
            }
            if best.map_or(true, |b| ll > b.0 + TIE || (has_w && ll > b.0 - TIE)) {
                best = Some((ll, rep));
                jn[sl].new = Some((seqs[k].clone(), pr, al[rep].name.clone()));
            }
        }
        let best = best.unwrap();
        names[sl] = al[best.1].name.clone();
        let mut m = [999.0f64; 2];
        let mut alt: [String; 2] = Default::default();
        for (ll, rep) in &allk {
            let lv = diff_level(&al[*rep].name, &names[sl]);
            for (ni, n) in [2u32, 3].iter().enumerate() {
                if lv <= *n && best.0 - ll < m[ni] {
                    m[ni] = best.0 - ll;
                    alt[ni] = al[*rep].name.clone();
                }
            }
        }
        rmarg.insert(sl, (m, alt));
        if slots.len() == 1 {
            names[1] = names[0].clone();
        }
        log(format!("{} exon-refine slot {} -> {} classes {}", g, sl, names[sl], seqs.len()));
    }
    // both slots changed: score the four combinations jointly
    if slots.len() == 2 && slots.iter().all(|&sl| jn[sl].orig.is_some() && jn[sl].new.as_ref().unwrap().0 != jn[sl].orig.as_ref().unwrap().0) {
        let (o0, n0, o1, n1) = (jn[0].orig.as_ref().unwrap(), jn[0].new.as_ref().unwrap(), jn[1].orig.as_ref().unwrap(), jn[1].new.as_ref().unwrap());
        let sq: Vec<&[u8]> = vec![&o0.0, &n0.0, &o1.0, &n1.0];
        if let Some((e, used)) = kern::edit_matrix(ctx.reads, &qn, &sq) {
            let kp = keep(&e, &used);
            let p: Vec<Vec<f64>> = e.iter().zip(kp.iter()).filter(|x| *x.1).map(|x| x.0.iter().map(|v| (-LAM * v.min(12.0)).exp()).collect()).collect();
            let mut comb: Vec<(f64, &str, &str)> = vec![];
            for a in ["orig", "new"] {
                for b in ["orig", "new"] {
                    let ca = if a == "orig" { 0 } else { 1 };
                    let cb = if b == "orig" { 2 } else { 3 };
                    let (pa, pb) = (if a == "orig" { o0.1 } else { n0.1 }, if b == "orig" { o1.1 } else { n1.1 });
                    let ll = np_sum(p.iter().map(|r| (0.5 * r[ca] + 0.5 * r[cb] + bg).ln())) + pa + pb;
                    comb.push((ll, a, b));
                }
            }
            // Python: comb.sort(reverse=True) on (ll, a, b)
            comb.sort_by(|x, y| y.0.partial_cmp(&x.0).unwrap().then(y.1.cmp(x.1)).then(y.2.cmp(x.2)));
            let nm = |sl: usize, c: &str| -> String {
                let j = if sl == 0 { (o0, n0) } else { (o1, n1) };
                if c == "orig" { j.0 .2.clone() } else { j.1 .2.clone() }
            };
            log(format!(
                "{} exon-refine joint [{}]",
                g,
                comb.iter().map(|(ll, a, b)| format!("({:.1}, '{}', '{}')", ll - comb[0].0, nm(0, a), nm(1, b))).collect::<Vec<_>>().join(", ")
            ));
            names = vec![nm(0, comb[0].1), nm(1, comb[0].2)];
            // the same two names to three fields with the slots exchanged are no rival (04:05:01:01/04:01:01:09
            // against 04:01:01:01/04:05:01:01): refine::siblings decides between them
            let same = |x: &(f64, &str, &str)| diff_level(&nm(0, x.1), &names[1]) >= 4 && diff_level(&nm(1, x.2), &names[0]) >= 4;
            let rival = comb[1..].iter().find(|x| !same(x)).unwrap_or(&comb[1]);
            let jm = comb[0].0 - rival.0;
            for (sl, c) in [(0usize, rival.1), (1, rival.2)] {
                let alt_name = nm(sl, c);
                if alt_name != names[sl] {
                    let lv = diff_level(&alt_name, &names[sl]);
                    let e = rmarg.get_mut(&sl).unwrap();
                    for (ni, n) in [2u32, 3].iter().enumerate() {
                        if lv <= *n && jm < e.0[ni] {
                            e.0[ni] = jm;
                            e.1[ni] = alt_name.clone();
                        }
                    }
                }
            }
        }
    }
    let mut qall = qall;
    if qall.len() > 6000 {
        qall.sort_by(|a, b| ctx.reads.names[*a].cmp(&ctx.reads.names[*b]));
        let step = (qall.len() / 6000).max(1);
        qall = qall.into_iter().step_by(step).collect();
    }
    Some(phase_check(ctx, g, &qall, win, names, rmarg, log))
}

/// decoy table is cached per gene from its first (stage B) call; the qnames passed here are irrelevant
fn qall_for_decoy(q: &[usize]) -> Vec<usize> {
    q.to_vec()
}

pub fn phase_check(ctx: &Ctx, g: &str, qnames: &[usize], win: [usize; 2], names: Vec<String>, rmarg: &mut RMarg, log: &dyn Fn(String)) -> Vec<String> {
    let al = ctx.al(g);
    if names[0] == names[1] {
        return names;
    }
    // all exon classes of the gene, insertion ordered
    let mut cls: Vec<(Exons, Vec<usize>)> = vec![];
    {
        let mut pos: AHashMap<&Exons, usize> = AHashMap::new();
        for (x, a) in al.iter().enumerate() {
            match pos.get(&a.exons) {
                Some(&p) => cls[p].1.push(x),
                None => {
                    pos.insert(&a.exons, cls.len());
                    cls.push((a.exons.clone(), vec![x]));
                }
            }
        }
    }
    let byname: AHashMap<&str, usize> = al.iter().enumerate().map(|(i, a)| (a.name.as_str(), i)).collect();
    let (fa, fb) = (byname[names[0].as_str()], byname[names[1].as_str()]);
    let (ea, eb) = (&al[fa].exons, &al[fb].exons);
    let get = |e: &Exons, k: u32| e.iter().find(|x| x.0 == k).map(|x| x.1.clone());
    let mut kk: Vec<u32> = ea.iter().map(|e| e.0).filter(|k| eb.iter().any(|x| x.0 == *k)).collect();
    kk.sort();
    if kk.is_empty() || kk.iter().any(|&k| get(ea, k).unwrap().len() != get(eb, k).unwrap().len()) {
        return names;
    }
    let mut d: Vec<(u32, usize)> = vec![];
    for &k in &kk {
        let (x, y) = (get(ea, k).unwrap(), get(eb, k).unwrap());
        for i in 0..x.len() {
            if x[i] != y[i] {
                d.push((k, i));
            }
        }
    }
    if !(2..=8).contains(&d.len()) {
        return names;
    }
    let dk: AHashSet<u32> = d.iter().map(|x| x.0).collect();
    let find = |c: &AHashMap<u32, Vec<u8>>| -> Option<usize> {
        let mut out: Vec<usize> = vec![];
        for (ci, (e, _)) in cls.iter().enumerate() {
            let has = |k: u32| e.iter().any(|x| x.0 == k);
            if dk.iter().all(|&k| has(k)) && kk.iter().all(|&k| !has(k) || get(e, k).unwrap() == c[&k]) {
                out.push(ci);
            }
        }
        // prefer the class defining the most exons (stable)
        out.sort_by(|a, b| cls[*b].0.len().cmp(&cls[*a].0.len()));
        out.first().copied()
    };
    let prior = |x: usize| ctx.pri.name_prior(g, &al[x].name);
    let mut alts: Vec<(usize, usize, Exons, Exons)> = vec![];
    for mask in 1u32..(1u32 << (d.len() - 1)) {
        let mut c: AHashMap<u32, Vec<u8>> = kk.iter().map(|&k| (k, get(ea, k).unwrap())).collect();
        let mut dd: AHashMap<u32, Vec<u8>> = kk.iter().map(|&k| (k, get(eb, k).unwrap())).collect();
        for bit in 0..(d.len() - 1) {
            if mask >> bit & 1 == 1 {
                let (k, i) = d[bit + 1];
                let (x, y) = (get(eb, k).unwrap()[i], get(ea, k).unwrap()[i]);
                c.get_mut(&k).unwrap()[i] = x;
                dd.get_mut(&k).unwrap()[i] = y;
            }
        }
        if let (Some(fc), Some(fd)) = (find(&c), find(&dd)) {
            let to = |m: &AHashMap<u32, Vec<u8>>| -> Exons { kk.iter().map(|&k| (k, m[&k].clone())).collect() };
            alts.push((fc, fd, to(&c), to(&dd)));
        }
    }
    if alts.is_empty() {
        return names;
    }
    let base_a: Exons = kk.iter().map(|&k| (k, get(ea, k).unwrap())).collect();
    let base_b: Exons = kk.iter().map(|&k| (k, get(eb, k).unwrap())).collect();
    let mut sq: Vec<Vec<u8>> = vec![transplant(al, win[0], &base_a), transplant(al, win[1], &base_b)];
    for (_, _, c, dd) in &alts {
        sq.push(transplant(al, win[0], c));
        sq.push(transplant(al, win[1], dd));
    }
    let sr: Vec<&[u8]> = sq.iter().map(|s| s.as_slice()).collect();
    let Some((e, _)) = kern::edit_matrix(ctx.reads, qnames, &sr) else { return names };
    let bg = (-LAM * BG_EDITS).exp();
    let p: Vec<Vec<f64>> = e.iter().filter(|r| min_row(r) <= 10.0).map(|r| r.iter().map(|v| (-LAM * v.min(12.0)).exp()).collect()).collect();
    let ll: Vec<f64> = (0..sq.len() / 2).map(|t| np_sum(p.iter().map(|r| (0.5 * r[2 * t] + 0.5 * r[2 * t + 1] + bg).ln()))).collect();
    let cur = (ll[0], prior(fa) + prior(fb), names[0].clone(), names[1].clone());
    let mut amb: Option<(f64, f64, String, String)> = None;
    for (t, (kc, kd, _, _)) in alts.iter().enumerate() {
        let (rc, rd) = (rep_of(al, &cls[*kc].1), rep_of(al, &cls[*kd].1));
        let cand = (ll[t + 1], prior(rc) + prior(rd), al[rc].name.clone(), al[rd].name.clone());
        log(format!("{} phase alternative {} {} reads {:.1} prior {:.1}", g, cand.2, cand.3, cand.0 - cur.0, cand.1 - cur.1));
        if cand.0 - cur.0 > -PH_T && amb.as_ref().map_or(true, |a| cand.0 + cand.1 > a.0 + a.1) {
            amb = Some(cand);
        }
    }
    let Some(amb) = amb else { return names };
    let (best, other) = if amb.0 - cur.0 > PH_T || amb.0 + amb.1 > cur.0 + cur.1 { (amb.clone(), cur.clone()) } else { (cur.clone(), amb.clone()) };
    // reads that hardly tell the two phases apart: the lead is what reads and allele frequencies say
    // together (two common alleles against two that were each described once: about 7). HLA_PHPRIOR=0:
    // no lead at all in that case, as up to 1.4
    let dm = if (amb.0 - cur.0).abs() > PH_T {
        (amb.0 - cur.0).abs()
    } else if std::env::var("HLA_PHPRIOR").map_or(true, |v| v != "0") {
        (best.0 + best.1 - other.0 - other.1).max(0.0)
    } else {
        0.0
    };
    for sl in 0..2 {
        let e = rmarg.entry(sl).or_insert(([999.0, 999.0], Default::default()));
        let (on, bn) = if sl == 0 { (&other.2, &best.2) } else { (&other.3, &best.3) };
        let lv = diff_level(on, bn);
        for (ni, n) in [2u32, 3].iter().enumerate() {
            if lv <= *n && dm < e.0[ni] {
                e.0[ni] = dm;
                e.1[ni] = on.clone();
            }
        }
    }
    log(format!("{} phase-ambiguous: {} {} vs {} {}", g, best.2, best.3, other.2, other.3));
    vec![best.2, best.3]
}

/// The exon refinement picks alleles by their exons, often one whose whole genomic sequence stage B
/// never compared with that of its siblings (A*11:347N was the best of stage B, A*11:01:01:01 the one
/// of the exons). Here stage B judges the alleles with the same first three fields for the replaced
/// slots: the best one is taken, with its lead over the next. HLA_SIBLEAD=0: names as they are, no
/// lead at field 4.
pub fn siblings(ctx: &Ctx, g: &str, qnames: &[usize], r: &StageB, names: &mut [String], log: &dyn Fn(String)) -> [Option<(f64, String)>; 2] {
    let mut out = [None, None];
    if std::env::var("HLA_SIBLEAD").map_or(false, |v| v == "0") {
        return out;
    }
    let al = ctx.al(g);
    let bn = [&al[r.cand[r.pair.0]].name, &al[r.cand[r.pair.1]].name];
    let new = [0, 1].map(|k| diff_level(&names[k], bn[k]) <= 3 && names[k] != "-");
    if !new[0] && !new[1] {
        return out;
    }
    let group = |k: usize| -> Vec<usize> {
        if !new[k] {
            return al.iter().position(|a| a.name == names[k]).into_iter().collect();
        }
        let at = al.iter().position(|a| a.name == names[k]);
        if at.map_or(true, |i| al[i].imputed) {
            return at.into_iter().collect();
        }
        (0..al.len()).filter(|&i| !al[i].imputed && diff_level(&al[i].name, &names[k]) >= 4).take(400).collect()
    };
    let gr = [group(0), group(1)];
    if gr[0].is_empty() || gr[1].is_empty() {
        return out;
    }
    let cand: Vec<usize> = gr[0].iter().chain(&gr[1]).copied().collect::<std::collections::BTreeSet<_>>().into_iter().collect();
    let Some(b) = ctx.stage_b(g, qnames, &cand) else { return out };
    let at = |i: usize| cand.binary_search(&i).unwrap();
    let sc = |x: usize, y: usize| { let (x, y) = (at(x), at(y)); b.scores[&(x.min(y), x.max(y))] };
    let mut best = (f64::NEG_INFINITY, gr[0][0], gr[1][0]);
    for &x in &gr[0] {
        for &y in &gr[1] {
            let v = sc(x, y);
            if v > best.0 {
                best = (v, x, y);
            }
        }
    }
    let pick = [best.1, best.2];
    for k in 0..2 {
        if !new[k] {
            continue;
        }
        let mut lead = (999.0, String::new());
        for &x in gr[k].iter().filter(|&&x| x != pick[k] && !ctx.part_of(g, x, pick[k])) {
            for &y in &gr[1 - k] {
                // the same pair the other way round is no rival
                if x == pick[1 - k] && y == pick[k] {
                    continue;
                }
                let d = best.0 - sc(x, y);
                if y != pick[1 - k] && !ctx.pair_rival(g, d, (pick[k], pick[1 - k]), (x, y)) {
                    continue;
                }
                if d < lead.0 {
                    lead = (d, al[x].name.clone());
                }
            }
        }
        let name = al[pick[k]].name.clone();
        log(format!("{g} siblings slot {} {} -> {} lead {:.1} over {}", k + 1, names[k], name, lead.0, lead.1));
        names[k] = name;
        out[k] = Some(lead);
    }
    out
}

/// Differences of two alleles, at most `max`: (start, end) in x and in z of each changed stretch. A length
/// change in a repeat takes in the whole repeat. None: more differences, or longer than 60 bases.
fn small_diffs(x: &[u8], z: &[u8], max: usize) -> Option<Vec<(usize, usize, usize, usize)>> {
    const K: usize = 32;
    const N: usize = 10;
    if x.len() < K || z.len() < K {
        return None;
    }
    let find = |h: &[u8], n: &[u8]| h.windows(n.len()).position(|w| w == n);
    let (mut i, mut j) = match find(z, &x[..K]) {
        Some(p) => (0, p),
        None => (find(x, &z[..K])?, 0),
    };
    let same = |a: usize, b: usize| a + N <= x.len() && b + N <= z.len() && x[a..a + N] == z[b..b + N];
    let mut out = vec![];
    while i < x.len() && j < z.len() {
        if x[i] == z[j] {
            i += 1;
            j += 1;
            continue;
        }
        if out.len() == max || i + N + 1 > x.len() || j + N + 1 > z.len() {
            return None;
        }
        if same(i + 1, j + 1) {
            out.push((i, i + 1, j, j + 1));
            i += 1;
            j += 1;
            continue;
        }
        let l = (1..=60).find(|&l| same(i + l, j) || same(i, j + l))?;
        let (li, lj) = if same(i + l, j) { (l, 0) } else { (0, l) };
        // the repeat to the left of the change
        let (s, e, a, b) = if li > 0 { (x, i, i, i + l) } else { (z, j, j, j + l) };
        let r = (0..a).take_while(|&r| s[a - 1 - r] == s[b - 1 - r]).count().min(e).min(i).min(j);
        out.push((i - r, i + li, j - r, j + lj));
        i += li;
        j += lj;
    }
    Some(out)
}

/// Where `c` stands in `h` with at most two other bases, all of them in the outer `f` bases on either side
/// and not next to the middle; None when that is not one place only
fn near(h: &[u8], c: &[u8], f: usize) -> Option<usize> {
    let (a, b) = (f - 1, c.len() - f + 1);
    let mut hit = None;
    for (p, w) in h.windows(c.len()).enumerate() {
        if w[a..b] == c[a..b] && w.iter().zip(c).filter(|(x, y)| x != y).count() <= 2 {
            if hit.is_some() {
                return None;
            }
            hit = Some(p);
        }
    }
    hit
}

/// new sites on a described sequence are this much rarer than the described base (natural logarithm)
const SWAP_NEW: f64 = 9.0;

/// A site at which both alleles of the pair (x, y) differ says nothing about which of them carries which
/// base when no read pair reaches from it to the next difference. Stage B only sees the pairs that
/// the database describes. Its record of y can be wrong there: records without the outer introns
/// borrow the flanks of a relative (HG02282: the borrowed start of DPA1*02:12:01 has G at 137, the
/// genome A, so DPA1*01:03:01:35 with G was read as 01:03:01:31 with A, lead 43). For each sibling z of
/// x (same three fields, at most four small changes) whose bases at these sites are the ones of y, this
/// compares (x, y) with (z, y carrying the bases of x), each with the bases of y that suit it best. Returned per slot: the smallest lead and the
/// sibling. A site inside the described part of y costs the pair SWAP_NEW, one in a borrowed part nothing.
/// HLA_SWAP=0: off. A lead of -6 or less means that the sibling fits better: it is named when it leads the
/// other siblings by 4 as well.
///
/// New sites found on y are written into it first, and then every sibling of x counts: HG04115
/// F*01:01:01:28 with 832:T>C next to F*01:01:01:01, read as 01:01:01:59 because 834:C fitted neither.
pub fn swaps(ctx: &Ctx, g: &str, qnames: &[usize], fin: &[String; 2], new: Option<&[Vec<crate::novel::Site>; 2]>, log: &dyn Fn(String)) -> ([Option<(f64, String)>; 2], [bool; 2]) {
    const F: usize = 14;
    let mut out = [None, None];
    let mut better = [false, false];
    if fin[0] == fin[1] || std::env::var("HLA_SWAP").map_or(false, |v| v == "0") {
        return (out, better);
    }
    let al = ctx.al(g);
    let at = |n: &str| al.iter().position(|a| a.name == n && !a.imputed);
    let (Some(a), Some(b)) = (at(&fin[0]), at(&fin[1])) else { return (out, better) };
    let find = |h: &[u8], n: &[u8]| h.windows(n.len()).position(|w| w == n);
    for (k, (x, y)) in [(a, b), (b, a)].into_iter().enumerate() {
        // a slot with new sites stops at three fields anyway
        if new.map_or(false, |n| !n[k].is_empty()) {
            continue;
        }
        let gx = &al[x].genomic;
        let own = match (&al[y].orig, al[y].extended) {
            (Some(o), true) => find(&al[y].genomic, o).map(|p| (p, p + o.len())),
            _ => None,
        };
        let mut gy = al[y].genomic.clone();
        let mut seqs: Vec<Vec<u8>> = ctx.cand_seqs(g, &[x, y]);
        let mut changed = false;
        for s in new.map_or(&[][..], |n| &n[1 - k]).iter().filter(|s| !s.either) {
            let w = s.what.as_bytes();
            if w.len() < 3 || w[1] != b'>' || s.pos < F || s.pos + F >= gy.len() || gy[s.pos] != w[0] {
                continue;
            }
            if let Some(p) = find(&seqs[1], &gy[s.pos - F..s.pos + F + 1]) {
                seqs[1][p + F] = w[2];
                gy[s.pos] = w[2];
                changed = true;
            }
        }
        let gy = &gy;
        let mut alts: Vec<(usize, usize, f64, bool)> = vec![];
        'z: for z in 0..al.len() {
            if z == x || z == y || al[z].imputed || diff_level(&al[z].name, &al[x].name) < 4 || diff_level(&al[z].name, &al[x].name) == 9 || ctx.part_of(g, z, x) {
                continue;
            }
            let gz = &al[z].genomic;
            let Some(sites) = small_diffs(gx, gz, 4) else { continue };
            if sites.is_empty() { continue; }
            // z, and y with the bases of x and with those of z
            let (mut zs, mut yx, mut yz) = (seqs[0].clone(), seqs[1].clone(), seqs[1].clone());
            let mut cost = 0.0;
            let mut borrowed = false;
            for &(i0, i1, j0, j1) in &sites {
                if i0 < F || i1 + F > gx.len() || j0 < F || j1 + F > gz.len() { continue 'z; }
                let (cx, cz) = (&gx[i0 - F..i1 + F], &gz[j0 - F..j1 + F]);
                let (mx, mz) = (&gx[i0..i1], &gz[j0..j1]);
                let Some(pz) = find(&zs, cx) else { continue 'z };
                let (inx, inz) = (find(gy, cx).or_else(|| near(gy, cx, F)), find(gy, cz).or_else(|| near(gy, cz, F)));
                let Some(p) = inz.or(inx) else { continue 'z };
                if own.map_or(true, |o| p + F >= o.0 && p + F < o.1) {
                    // described with the base of x: an ordinary rival, stage B compared it
                    if inx.is_some() {
                        if !changed { continue 'z; }
                        zs.splice(pz + F..pz + F + mx.len(), mz.iter().copied());
                        continue;
                    }
                    cost += SWAP_NEW;
                } else {
                    borrowed = true;
                }
                if cost > 2.0 * SWAP_NEW { continue 'z; }
                let (py, l) = match (find(&yz, cz).or_else(|| near(&yz, cz, F)), find(&yz, cx).or_else(|| near(&yz, cx, F))) {
                    (Some(p), _) => (p + F, mz.len()),
                    (_, Some(p)) => (p + F, mx.len()),
                    _ => continue 'z,
                };
                zs.splice(pz + F..pz + F + mx.len(), mz.iter().copied());
                // both copies of y are changed at the same place as long as they have the same length there
                let shift = yx.len() as i64 - yz.len() as i64;
                let q = if sites.len() == 1 || shift == 0 { py } else { continue 'z };
                yx.splice(q..q + l, mx.iter().copied());
                yz.splice(py..py + l, mz.iter().copied());
            }
            let n = seqs.len();
            seqs.extend([zs, yx, yz]);
            alts.push((z, n, cost, borrowed));
            if alts.len() >= 40 { break; }
        }
        if alts.is_empty() { continue; }
        let sr: Vec<&[u8]> = seqs.iter().map(|s| s.as_slice()).collect();
        let Some((e, used)) = kern::edit_matrix(ctx.reads, qnames, &sr) else { continue };
        let keep = ctx.keep_rows(g, qnames, &e, &used);
        let bg = (-LAM * BG_EDITS).exp();
        let pr = |v: f64| (-LAM * v.min(12.0)).exp();
        let ll = |i: usize, j: usize| -> f64 { e.iter().zip(&keep).filter(|r| *r.1).map(|(r, _)| (0.5 * pr(r[i]) + 0.5 * pr(r[j]) + bg).ln()).sum() };
        let mut lead = (f64::INFINITY, String::new());
        let mut next = 0.0f64; // the call itself
        let mut lent = false;
        for (z, n, cost, borrowed) in alts {
            let nm = [al[x].name.as_str(), al[z].name.as_str()];
            let yn = al[y].name.as_str();
            let odds = ((crate::prior::Priors::seen_count(nm[0]) + 0.5) / (crate::prior::Priors::seen_count(nm[1]) + 0.5)).ln();
            let raw = ll(0, n + 2).max(ll(0, n + 1) - cost) - ll(n, n + 2).max(ll(n, n + 1) - cost);
            let d = raw + odds;
            log(format!("{g} swap slot {} {} against {} with {yn} changed: reads {raw:.1} cost {cost:.1} seen {odds:.1}", k + 1, nm[0], nm[1]));
            if d < lead.0 {
                next = next.min(lead.0);
                lead = (d, al[z].name.clone());
                lent = borrowed;
            } else {
                next = next.min(d);
            }
        }
        // Where the record of the other allele is borrowed, its flank can be wrong in more than one place
        // and pull reads to z (NA18906 C*04:01:01:75 next to C*02:10:04): the name stays, three fields.
        better[k] = !lent && lead.0 <= -6.0 && next - lead.0 >= 4.0;
        if better[k] {
            lead.0 = next - lead.0;
        }
        out[k] = Some(lead);
    }
    (out, better)
}

#[cfg(test)]
mod swap_tests {
    use super::{near, small_diffs};

    #[test]
    fn small_changes() {
        let head = b"ACGTTGCATCGGATTACAGGCATCTTGACCATGCA";
        let x = [&head[..], b"GATTTTTCAGGTCCATACGGA"].concat();
        let sub = [&head[..], b"GATTTTTCAGGACCATACGGA"].concat();
        let ins = [&head[..], b"GATTTTTTCAGGTCCATACGGA"].concat();
        assert_eq!(small_diffs(&x, &x, 4), Some(vec![]));
        let n = head.len();
        assert_eq!(small_diffs(&x, &sub, 4), None); // too close to the end to be sure
        let long = |v: &[u8]| [v, b"CCTAGGATCCAGTTGA"].concat();
        assert_eq!(small_diffs(&long(&x), &long(&sub), 4), Some(vec![(n + 11, n + 12, n + 11, n + 12)]));
        // one T more: the whole run of T is the changed stretch
        assert_eq!(small_diffs(&long(&x), &long(&ins), 4), Some(vec![(n + 2, n + 7, n + 2, n + 8)]));
        assert_eq!(near(&long(&x), b"CATCTTGACCATGCAG", 7), Some(20));
        assert_eq!(near(&long(&x), b"CTTCTTGACCATGCAG", 7), Some(20));
        assert_eq!(near(&long(&x), b"CATCTTGTCCATGCAG", 7), None);
    }
}
