//! Residual variants: positions where the reads consistently disagree with the called allele.
//! A called allele with such a site is the nearest database allele of a new allele, so its
//! fourth field (or more, if the site is exonic) is not an exact statement.
/// how far from a gene end a new site needs near-unanimous reads
/// two alleles: a repeat length that less than half of the reads show is not verified. HLA_REPHALF=0: off
static REPHALF: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| std::env::var("HLA_REPHALF").map_or(true, |v| v != "0"));
/// bases without any read from which on the fourth field is not verified
static BLIND_MIN: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| std::env::var("HLA_BLINDMIN").ok().and_then(|v| v.parse().ok()).unwrap_or(200));
static SHARE: std::sync::LazyLock<f64> = std::sync::LazyLock::new(|| std::env::var("HLA_SHARE").ok().and_then(|v| v.parse().ok()).unwrap_or(0.3));
static NOV_EDGE: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| std::env::var("HLA_NOV_EDGE").ok().and_then(|v| v.parse().ok()).unwrap_or(15));
use crate::align::{aligner, Preset};
use crate::stageb::Ctx;
use ahash::AHashMap;

/// reads per position in the exons of each called allele, from the pass that searches new sites:
/// gene, slot (0, 1), the allele, whether both slots carry it, the depth per exon position. Only
/// recorded for the box plots of PREFIX.details.json; the result does not depend on it.
pub type ExonDepth = (String, usize, String, bool, Vec<u32>);
static EXON_DEPTH: std::sync::Mutex<Vec<ExonDepth>> = std::sync::Mutex::new(Vec::new());

/// the depths recorded so far, sorted by gene and slot; the store is emptied
pub fn take_exon_depth() -> Vec<ExonDepth> {
    let mut v = std::mem::take(&mut *EXON_DEPTH.lock().unwrap());
    v.sort_by(|a, b| (&a.0, a.1).cmp(&(&b.0, b.1)));
    v
}

pub struct Site {
    pub pos: usize,
    pub what: String,
    pub alt: usize,
    pub depth: usize,
    pub exon: bool,
    /// seen only in reads that fit both called alleles equally: the site belongs to one of the two
    pub either: bool,
}

struct Aln {
    nm: i64,
    st: usize,
    en: usize,
    /// (position on the allele, description)
    diffs: Vec<(usize, String)>,
    /// edits without the clip penalty
    raw: i64,
    /// allele positions where a long piece of the read was cut off
    clips: Vec<usize>,
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|c| match c { b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', _ => b'N' }).collect()
}

fn parse_cs(cs: &str, mut pos: usize) -> Vec<(usize, String)> {
    let b = cs.as_bytes();
    let mut out = vec![];
    let mut i = 0;
    while i < b.len() {
        let op = b[i];
        i += 1;
        let s = i;
        while i < b.len() && !matches!(b[i], b':' | b'*' | b'+' | b'-' | b'~') {
            i += 1;
        }
        let v = &cs[s..i];
        match op {
            b':' => pos += v.parse::<usize>().unwrap_or(0),
            b'*' => {
                out.push((pos, format!("{}>{}", v[..1].to_uppercase(), v[1..].to_uppercase())));
                pos += 1;
            }
            b'-' => {
                out.push((pos, format!("del{}", v.to_uppercase())));
                pos += v.len();
            }
            b'+' => out.push((pos, format!("ins{}", v.to_uppercase()))),
            _ => {}
        }
    }
    out
}

fn best(al: &crate::aln::Index, q: &[u8], t: &[u8]) -> Option<Aln> {
    let hs = al.map(q);
    let m = hs.into_iter().find(|m| m.primary)?;
    let fwd = m.fwd;
    // query in target orientation
    let qo: Vec<u8> = if fwd { q.to_vec() } else { revcomp(q) };
    let (mut qs, mut qe) = if fwd { (m.q_st, m.q_en) } else { (q.len() - m.q_en, q.len() - m.q_st) };
    let (mut ts, mut te) = (m.r_st, m.r_en);
    let mut diffs = parse_cs(&m.cs(q, t), ts);
    let mut nm = m.nm as i64;
    // one longer insertion or deletion is one event, not twenty edits: otherwise its reads are thrown out as junk
    if std::env::var("HLA_NOBIG").is_err() {
        for (_, w) in &diffs {
            let l = w.len() as i64 - 3;
            if (w.starts_with("del") || w.starts_with("ins")) && l >= 5 { nm -= l - 2; }
        }
    }
    let mut clips = vec![];
    let ext = std::env::var("HLA_NOEXT").is_err();
    // a clipped end is extended without gaps when it then fits with at most two mismatches:
    // a variant close to the end of a read or of the allele is otherwise invisible
    if qs > 0 {
        let room = qs.min(ts);
        let mm: Vec<usize> = (1..=room).filter(|&d| qo[qs - d] != t[ts - d]).map(|d| ts - d).collect();
        if ext && room > 0 && mm.len() <= 2 && (room == qs || ts == room) {
            for p in &mm { diffs.push((*p, format!("{}>{}", t[*p] as char, qo[qs - (ts - *p)] as char))); }
            nm += mm.len() as i64; ts -= room; qs -= room;
        } else if qs >= 12 { clips.push(ts); }
    }
    if qe < qo.len() {
        let rest = qo.len() - qe;
        let room = rest.min(t.len().saturating_sub(te));
        let mm: Vec<usize> = (0..room).filter(|&d| qo[qe + d] != t[te + d]).map(|d| te + d).collect();
        if ext && room > 0 && mm.len() <= 2 && (room == rest || te + room == t.len()) {
            for p in &mm { diffs.push((*p, format!("{}>{}", t[*p] as char, qo[qe + (*p - te)] as char))); }
            nm += mm.len() as i64; te += room; qe += room;
        } else if rest >= 12 { clips.push(te.min(t.len() - 1)); }
    }
    // what still hangs over counts as edits so that junk does not look like a clean read;
    // bases beyond the end of the allele are no evidence against it
    let over_l = if ts == 0 { 0 } else { qs as i64 };
    let over_r = if te >= t.len() { 0 } else { (qo.len() - qe) as i64 };
    let clip = if ext { over_l + over_r } else { qs as i64 + (qo.len() - qe) as i64 };
    Some(Aln { nm: nm + clip, raw: nm, st: ts, en: te, diffs, clips })
}

/// bases a read must cover on both sides of a repeat to count as spanning it
const REP_FLANK: usize = 10;

fn hp_run(s: &[u8], p: usize) -> usize {
    let lo = p.saturating_sub(8);
    let hi = (p + 8).min(s.len());
    let (mut best, mut run) = (1, 1);
    for k in lo + 1..hi {
        if s[k] == s[k - 1] { run += 1; best = best.max(run); } else { run = 1; }
    }
    best
}

/// Single-base runs of 8 or more and short tandem repeats (unit 2 to 6, four copies and 12 bases or
/// more) as half-open intervals. Their length is where short reads and assemblies disagree most.
pub fn repeats(s: &[u8]) -> Vec<(usize, usize)> {
    let mut out: Vec<(usize, usize)> = vec![];
    let n = s.len();
    for u in 1..=6usize {
        let mut i = 0;
        while i + 2 * u <= n {
            let mut j = i + u;
            while j < n && s[j] == s[j - u] { j += 1; }
            let len = j - i;
            let ok = if u == 1 { len >= 8 } else { len >= 4 * u && len >= 12 };
            // a unit that is itself a run of one base is the single-base case
            if ok && !(u > 1 && s[i..i + u].iter().all(|&c| c == s[i])) {
                if !out.iter().any(|&(a, b)| i < b && a < j) { out.push((i, j)); }
                i = j;
            } else {
                i += 1;
            }
        }
    }
    out.sort();
    out
}

/// Repeats that touch each other, such as (GT)n(GA)n in the DRB introns, joined into one stretch: a
/// length change at their border is written into one or the other by the aligner, so neither shows
/// it on its own. The joined stretch stands beside its parts.
pub fn join_repeats(mut v: Vec<(usize, usize)>) -> Vec<(usize, usize)> {
    let mut add = vec![];
    let mut i = 0;
    while i < v.len() {
        let mut j = i;
        while j + 1 < v.len() && v[j + 1].0 <= v[j].1 + 2 { j += 1; }
        if j > i { add.push((v[i].0, v[j].1)); }
        i = j + 1;
    }
    v.extend(add);
    v.sort_unstable();
    v
}

/// sites per called allele (index 0 = first name, 1 = second; identical names share one entry)
/// Repeats in which `x` and `y` differ in length, when they differ in nothing else where both have
/// sequence: (index into `reps`, length of y minus length of x). None when they differ elsewhere too,
/// Some(empty) when the shared stretch is identical.
pub fn repeat_only_diffs(x: &[u8], y: &[u8], reps: &[(usize, usize)]) -> Option<Vec<(usize, i64)>> {
    const K: usize = 32;
    if x.len() < K || y.len() < K {
        return None;
    }
    let find = |h: &[u8], n: &[u8]| h.windows(n.len()).position(|w| w == n);
    let (mut i, mut j) = match find(y, &x[..K]) {
        Some(p) => (0, p),
        None => (find(x, &y[..K])?, 0),
    };
    let mut out = vec![];
    while i < x.len() && j < y.len() {
        if x[i] == y[j] {
            i += 1;
            j += 1;
            continue;
        }
        // a mismatch must sit in a repeat of x (or right after it): find where x continues in y
        let ri = reps.iter().position(|&(rs, re)| rs <= i && i <= re)?;
        let (rs, re) = reps[ri];
        let flank = &x[re..(re + 12).min(x.len())];
        if flank.len() < 12 {
            return Some(out);
        }
        let ys = j - (i - rs);
        let lim = (ys + (re - rs) * 2 + 60).min(y.len());
        if ys >= lim {
            return None;
        }
        let ye = ys + find(&y[ys..lim], flank)?;
        let d = (ye - ys) as i64 - (re - rs) as i64;
        if d == 0 {
            return None;
        }
        out.push((ri, d));
        i = re;
        j = ye;
    }
    Some(out)
}

pub fn sites(ctx: &Ctx, g: &str, qnames: &[usize], names: [&str; 2]) -> [Vec<Site>; 2] {
    sites_with(ctx, g, qnames, names, [&[], &[]])
}

/// `rivals`: per slot the alleles that stand against the call at the fourth field. When the call
/// differs from one of them only in the length of a repeat, the reads that span that repeat must
/// show the length of the call: at least three of them, and three times as many as show the
/// rival's length. Otherwise the length is not verified and neither is the fourth field
/// (`repunverified`, three fields hold). HLA_REP4=0: off.
pub fn sites_with(ctx: &Ctx, g: &str, qnames: &[usize], names: [&str; 2], rivals: [&[String]; 2]) -> [Vec<Site>; 2] {
    let al = ctx.al(g);
    let find = |n: &str| al.iter().find(|a| a.name == n);
    let hom = names[0] == names[1] || names[1] == "-";
    let Some(a0) = find(names[0]) else { return [vec![], vec![]] };
    let a1 = if hom { a0 } else { match find(names[1]) { Some(x) => x, None => return [vec![], vec![]] } };
    let seqs = [&a0.genomic, &a1.genomic];
    let na = if hom { 1 } else { 2 };
    let aln: Vec<_> = (0..na).map(|k| aligner(seqs[k], Preset::Sr)).collect();
    // per allele: depth and alternative counts, for reads specific to it and for shared reads
    let mut dspec: Vec<Vec<u32>> = (0..na).map(|k| vec![0; seqs[k].len() + 1]).collect();
    let mut dshared = dspec.clone();
    let mut alt: Vec<AHashMap<(usize, String), (u32, u32)>> = (0..na).map(|_| AHashMap::new()).collect();
    // pairs that fit the other allele slightly better: depth and differences on the losing allele
    let mut dlose = dspec.clone();
    // reads that prefer this allele by two or more edits: they tie a position to this haplotype
    let mut dlink = dspec.clone();
    let mut clipn: Vec<AHashMap<usize, u32>> = (0..na).map(|_| AHashMap::new()).collect();
    let mut altl: Vec<AHashMap<(usize, String), u32>> = (0..na).map(|_| AHashMap::new()).collect();
    // repeat lengths: per repeat the length change seen in reads that span it with both flanks
    let reps: Vec<Vec<(usize, usize)>> = (0..na).map(|k| if std::env::var("HLA_NOREP").is_ok() { vec![] } else { repeats(seqs[k]) }).collect();
    let reps: Vec<Vec<(usize, usize)>> = if std::env::var("HLA_REPJOIN").map_or(true, |v| v != "0") { reps.into_iter().map(join_repeats).collect() } else { reps };
    let mut replen: Vec<Vec<AHashMap<i64, (u32, u32)>>> = (0..na).map(|k| vec![AHashMap::new(); reps[k].len()]).collect();
    // the same for pairs that fit the other allele better: (this allele's length, another length)
    let mut replose: Vec<Vec<(u32, u32)>> = (0..na).map(|k| vec![(0, 0); reps[k].len()]).collect();
    // repeats that an alignment spans, with the length it shows less the length of the allele
    let spans = |k: usize, a: &Aln| -> Vec<(usize, i64)> {
        let mut out = vec![];
        let i0 = reps[k].partition_point(|&(_, e)| e + REP_FLANK <= a.st);
        for (ri, &(rs, re)) in reps[k].iter().enumerate().skip(i0) {
            if rs >= a.en { break; }
            if a.st + REP_FLANK > rs || re + REP_FLANK > a.en { continue; }
            let mut d = 0i64;
            for (p, w) in &a.diffs {
                if *p + 1 < rs || *p > re { continue; }
                if w.starts_with("ins") { d += w.len() as i64 - 3; } else if w.starts_with("del") { d -= w.len() as i64 - 3; }
            }
            out.push((ri, d));
        }
        out
    };
    // not for HLA-V: no gain there on the development samples (one true site lost, one false removed)
    let dmin: AHashMap<usize, f64> = if std::env::var("HLA_NOPARA").is_err() && g != "V" && (!crate::stageb::decoys(g).is_empty() || ctx.db.genome_decoy.contains_key(g)) { ctx.decoy_min(g, qnames) } else { AHashMap::new() };
    // pairs that fit both alleles equally: per allele the stretches they cover and the differences they
    // show there; they tie neighbouring new sites to each other (see `phase_shared`)
    let mut links: Vec<[(Vec<(usize, usize)>, Vec<(usize, String)>); 2]> = vec![];
    let mut firm: [AHashMap<(usize, String), u32>; 2] = [AHashMap::new(), AHashMap::new()];
    for &q in qnames {
        let Some(r) = ctx.reads.get(q) else { continue };
        let mut per: Vec<Option<(i64, Vec<Aln>)>> = vec![];
        for k in 0..na {
            let mut tot = 0i64;
            let mut v = vec![];
            let mut ok = true;
            for m in r.iter().flatten() {
                let a = best(&aln[k], m, seqs[k]);
                if let Some(a) = &a { if a.raw <= 2 { for c in &a.clips { *clipn[k].entry(*c).or_insert(0) += 1; } } }
                match a {
                    Some(a) => { tot += a.nm; v.push(a); }
                    None => { ok = false; }
                }
            }
            // a pair with a mate that does not align to this allele is no evidence about it
            per.push(if ok && !v.is_empty() { Some((tot, v)) } else { None });
        }
        let bestnm = per.iter().flatten().map(|x| x.0).min();
        let Some(bn) = bestnm else { continue };
        // a pair may carry several new variants; junk is kept out by the repeat mask and the clip penalty
        if bn > 8 {
            continue;
        }
        // a pair that a related gene explains better (HLA-Y, -J, -K beside HLA-A, DQA2 beside DQA1) is
        // left out, as it is when the alleles are scored
        if dmin.get(&q).map_or(false, |d| *d < bn as f64) {
            continue;
        }
        let winners: Vec<usize> = (0..na).filter(|&k| per[k].as_ref().map_or(false, |x| x.0 == bn)).collect();
        let shared = winners.len() > 1 || hom;
        for k in 0..na {
            if winners.contains(&k) { continue; }
            if let Some((t, v)) = per[k].as_ref() {
                if *t <= bn + 3 {
                    for a in v {
                        for p in a.st..a.en.min(seqs[k].len()) { dlose[k][p] += 1; }
                        for (ri, d) in spans(k, a) { if d == 0 { replose[k][ri].0 += 1 } else { replose[k][ri].1 += 1 } }
                        for (p, w) in &a.diffs {
                            if *p < a.st + 2 || *p + 2 > a.en { continue; }
                            *altl[k].entry((*p, w.clone())).or_insert(0) += 1;
                        }
                    }
                }
            }
        }
        if !shared && na == 2 {
            let k = winners[0];
            let o = 1 - k;
            let margin = per[o].as_ref().map_or(99, |x| x.0 - bn);
            if margin >= 2 {
                for a in &per[k].as_ref().unwrap().1 {
                    for p in a.st..a.en.min(seqs[k].len()) { dlink[k][p] += 1; }
                }
            }
        }
        if na == 2 && winners.len() == 2 {
            let side = |k: usize| {
                let v = &per[k].as_ref().unwrap().1;
                let cov: Vec<(usize, usize)> = v.iter().map(|a| (a.st + 2, a.en.saturating_sub(2))).collect();
                let df: Vec<(usize, String)> = v.iter().flat_map(|a| a.diffs.iter().filter(|(p, _)| *p >= a.st + 2 && *p + 2 <= a.en).cloned()).collect();
                (cov, df)
            };
            links.push([side(0), side(1)]);
        }
        for &k in &winners {
            for a in &per[k].as_ref().unwrap().1 {
                let d = if shared { &mut dshared[k] } else { &mut dspec[k] };
                for p in a.st..a.en.min(seqs[k].len()) {
                    d[p] += 1;
                }
                for (ri, d) in spans(k, a) {
                    let e = replen[k][ri].entry(d).or_insert((0, 0));
                    if shared { e.1 += 1 } else { e.0 += 1 }
                }
                for (p, w) in &a.diffs {
                    // ignore the last bases of an alignment, where a clipped indel shows as substitutions
                    if *p < a.st + 2 || *p + 2 > a.en {
                        continue;
                    }
                    let e = alt[k].entry((*p, w.clone())).or_insert((0, 0));
                    if shared { e.1 += 1 } else { e.0 += 1 }
                }
            }
        }
    }
    let mut out: [Vec<Site>; 2] = [vec![], vec![]];
    let mut own: [(usize, usize); 2] = [(0, usize::MAX), (0, usize::MAX)];
    for k in 0..na {
        let a = if k == 0 { a0 } else { a1 };
        // exon intervals on the genomic sequence
        let mut ex: Vec<(usize, usize)> = vec![];
        for (_, e) in &a.exons {
            if e.len() >= 20 {
                if let Some(p) = a.genomic.windows(e.len()).position(|w| w == e.as_slice()) {
                    ex.push((p, p + e.len()));
                }
            }
        }
        // an extended allele carries donor flanks: only its own sequence can show a new variant
        let (own_s, own_e) = match (&a.orig, a.extended) {
            (Some(o), true) if o.len() >= 50 => match a.genomic.windows(o.len()).position(|w| w == o.as_slice()) {
                Some(p) => (p, p + o.len()),
                None => (0, 0),
            },
            _ => (0, a.genomic.len()),
        };
        own[k] = (own_s, own_e);
        if !ex.is_empty() {
            let d: Vec<u32> = ex.iter().flat_map(|&(s, e)| s..e).map(|p| dspec[k][p] + dshared[k][p]).collect();
            EXON_DEPTH.lock().unwrap().push((g.to_string(), k, a.name.clone(), hom, d));
        }
        let mut tot: Vec<u32> = dspec[k].iter().zip(dshared[k].iter()).map(|(x, y)| x + y).collect();
        tot.sort();
        let med = tot[tot.len() / 2].max(1);
        let mut v: Vec<Site> = vec![];
        // reads a new site needs: five at the usual depth, fewer where the allele is thinly covered
        // (at 10x a variant on one copy is carried by about five reads, so half of them were missed)
        let nmin: u32 = std::env::var("HLA_NMIN").ok().and_then(|x| x.parse().ok()).unwrap_or(if med < 12 { 3 } else if med < 18 { 4 } else { 5 });
        let dbg: Option<(String, usize)> = std::env::var("HLA_NOVDBG").ok().and_then(|v| { let mut it = v.split(':'); Some((it.next()?.to_string(), it.next()?.parse().ok()?)) });
        if let Some((dg, dp)) = &dbg {
            if dg == g {
                for q in dp.saturating_sub(3)..(*dp + 3).min(seqs[k].len()) {
                    let alts: Vec<String> = alt[k].iter().filter(|((p, _), _)| *p == q).map(|((_, w), (a, b))| format!("{w}:{a}+{b}")).collect();
                    let la: Vec<String> = altl[k].iter().filter(|((p, _), _)| *p == q).map(|((_, w), a)| format!("{w}:{a}")).collect();
                    eprintln!("NOVDBG {g} slot{k} {} pos {q} spec {} shared {} lose {} med {med} own {own_s}-{own_e} len {} {:?} lose {:?}", a.name, dspec[k][q], dshared[k][q], dlose[k][q], seqs[k].len(), alts, la);
                }
            }
        }
        for ((p, w), (cs, csh)) in &alt[k] {
            let (ds, dsh) = (dspec[k][*p], dshared[k][*p]);
            let n = cs + csh;
            // reads carrying a longer insertion or deletion are mostly cut off instead of aligned across it,
            // so far fewer of them show it
            let big = (w.starts_with("del") || w.starts_with("ins")) && w.len() >= 8;
            // few pairs belong to this allele alone here, but all of them carry the new base, and pairs that
            // fit both carry it too (HG00642 DRA*01:02:02:11, 644:G>A in 4 of 4 and 4 of 19; NA19468 DRB1*10:01:01:03, 3325:G>A in 4 of 4). HLA_OWNALL=0: off
            let ownall = !hom && ds >= 4 && cs * 10 >= ds * 9 && csh * 7 >= dsh && w.contains('>') && std::env::var("HLA_OWNALL").map_or(true, |v| v != "0");
            let need = if big { 0.4 * ds as f64 + 0.2 * dsh as f64 } else { 0.7 * ds as f64 + 0.35 * dsh as f64 };
            if *p < own_s + 2 || *p + 2 > own_e {
                continue;
            }
            // reads that fit both alleles hold about half of each: a base in nearly a third of them is
            // still hardly an error, so the fourth field is not verified, but the protein stands
            // (HG02841 DRA 5190:T>C in 11 of 33). HLA_SHARE: that share, 0.35 = old behaviour
            let low = w.contains('>') && (hom || *cs == 0) && n >= 6 && (n as f64) < need && (n as f64) >= if hom { *SHARE * (ds + dsh) as f64 } else { 0.7 * ds as f64 + *SHARE * dsh as f64 };
            if (n < nmin && !ownall) || ((n as f64) < need && !ownall && !low) || ds + dsh > 2 * med {
                continue;
            }
            // the allele's own reads carry the base of the record: the new base is on the other allele
            // (HG01109 B*35:01:01:05, 3745:C>T in 1 of 8 own reads, 21 of 30 that fit both). HLA_OWNREF=0: off
            if !hom && !big && ds >= 5 && (*cs as f64) <= 0.25 * ds as f64 && std::env::var("HLA_OWNREF").map_or(true, |v| v != "0") {
                continue;
            }
            // the first and last bases of a gene attract reads of related genes: ask for near-unanimous reads
            // where the flanks of the related genes compete for those reads (class I, db::FLANKS), a base
            // exchange needs no more than anywhere else at the 3' end (HG00323 E*01:01:01:01, 3810:C>G; the 5' end of HLA-F is a
            // repeat in which the aligner misplaces bases). HLA_EDGESUB=0: off
            let edgesub = w.contains('>') && n >= 6 && *p > own_s + *NOV_EDGE && *p + 8 <= own_e && crate::db::FLANK_GENES.contains(&g) && std::env::var("HLA_EDGESUB").map_or(true, |v| v != "0");
            if !edgesub && (*p < own_s + *NOV_EDGE || *p + *NOV_EDGE > own_e) && (n as f64) < 0.9 * (ds + dsh) as f64 {
                continue;
            }
            // length changes of single-base runs: short reads stutter there, so ask for clear support
            // and leave long runs alone; ten reads are clear support (all 12 haplotypes with DOA*01:01:02:21
            // hold one T more than the record, in 21 of 44 reads of HG02723). HLA_HP10=0: off
            if w.starts_with("del") || w.starts_with("ins") {
                let hp = hp_run(seqs[k], *p);
                if hp > 12 || (hp >= 6 && (n < 6 || (n < 10 || std::env::var("HLA_HP10").map_or(false, |v| v == "0")) && (n as f64) < 0.8 * ds as f64 + 0.4 * dsh as f64)) {
                    continue;
                }
            }
            // thin coverage: enough to doubt the fourth field, not enough to doubt the protein
            let thin = ((ds + dsh) as f64) < 0.4 * med as f64;
            // DMA to TAP2: all such bases of 224 assembled genomes were real (HG03225 TAP2, 10123:T>C in 13 of 13)
            let sure = crate::output::extra_gene(g);
            v.push(Site { pos: *p, what: w.clone(), alt: n as usize, depth: (ds + dsh) as usize, exon: (sure || !thin && !low) && ex.iter().any(|&(s, e)| *p >= s && *p < e), either: !hom && *cs == 0 });
        }
        // alt[k] is a hash map: in a fixed order, so that every run names the same site of a repeat
        v.sort_by(|a, b| (a.pos, &a.what).cmp(&(b.pos, &b.what)));
        // repeat length: the reads that span a repeat agree on another length than the allele has
        for (ri, &(rs, re)) in reps[k].iter().enumerate() {
            if rs < own_s + 10 || re + 10 > own_e { continue; }
            let (mut ns, mut nsh) = (0u32, 0u32);
            for (_, (a, b)) in &replen[k][ri] { ns += a; nsh += b; }
            // no pair of this allele spans the repeat, and those that fit the other allele better show
            // another length: nothing shows that a copy with this length is there (HG01940
            // DRB1*14:02:01:01, 13 T). HLA_REPLOSE=0: off
            let (l0, l1) = replose[k][ri];
            // DRB genes: the few reads that span it mostly show other lengths (NA18945 DRB1*13:02:01:02,
            // (GT)n at 9013: one read each with 0, 2 and 4 bases more)
            let c0 = replen[k][ri].get(&0).map_or(0, |(a, b)| a + b);
            let few = !hom && g.starts_with("DRB") && ns + nsh >= 2 && ns + nsh < 4 + 2 * c0 && ns + nsh > 2 * c0;
            if na == 2 && (few || (ns + nsh <= 1 && l0 == 0 && l1 >= 7)) && std::env::var("HLA_REPLOSE").map_or(true, |v| v != "0") && !v.iter().any(|s| s.pos + 1 >= rs && s.pos <= re) {
                v.push(Site { pos: rs, what: format!("repunverified{}bp", re - rs), alt: c0 as usize, depth: if few { ns + nsh } else { l1 } as usize, exon: false, either: false });
                continue;
            }
            let Some((d, (cs, csh))) = replen[k][ri].iter().filter(|(d, _)| **d != 0).max_by_key(|(d, (a, b))| (a + b, -d.abs(), **d)).map(|(d, c)| (*d, *c)) else { continue };
            let n = cs + csh;
            if n < 4 || (n as f64) < 0.6 * ns as f64 + 0.3 * nsh as f64 || ns + nsh > 2 * med {
                // too few reads for a new variant, but most of the reads that span the repeat show another
                // length than the allele has: the length is not verified, and so is the fourth field not
                let c0 = replen[k][ri].get(&0).map_or(0, |(a, b)| a + b);
                if std::env::var("HLA_REPJOIN").map_or(true, |v| v != "0") && n >= 3 && (n > 2 * c0 || (*REPHALF && !hom && n >= 4 && n > c0)) && (hom || cs > 0) && ns + nsh <= 2 * med && !v.iter().any(|s| s.pos + 1 >= rs && s.pos <= re) {
                    v.push(Site { pos: rs, what: format!("repunverified{}bp", re - rs), alt: c0 as usize, depth: (ns + nsh) as usize, exon: false, either: false });
                }
                continue;
            }
            if (rs < own_s + *NOV_EDGE || re + *NOV_EDGE > own_e) && (n as f64) < 0.9 * (ns + nsh) as f64 { continue; }
            // the same change seen as an insertion or deletion: only reads that span the repeat can show it,
            // so they are its depth
            if let Some(x) = v.iter_mut().find(|s| s.pos + 1 >= rs && s.pos <= re) {
                let len = if x.what.starts_with("ins") { x.what.len() as i64 - 3 } else if x.what.starts_with("del") { 3 - x.what.len() as i64 } else { 0 };
                if std::env::var("HLA_REPJOIN").map_or(true, |v| v != "0") && len == d && (n as usize) * x.depth > x.alt * (ns + nsh) as usize {
                    x.alt = n as usize;
                    x.depth = (ns + nsh) as usize;
                }
                continue;
            }
            v.push(Site { pos: rs, what: format!("rep{:+}", d), alt: n as usize, depth: (ns + nsh) as usize, exon: ex.iter().any(|&(s, e)| rs < e && s < re), either: !hom && cs == 0 });
        }
        if std::env::var("HLA_REPDUMP").is_ok() {
            for (ri, &(rs, re)) in reps[k].iter().enumerate() {
                let (a0, b0) = replen[k][ri].get(&0).copied().unwrap_or((0, 0));
                let oth: u32 = replen[k][ri].iter().filter(|(d, _)| **d != 0).map(|(_, (x, y))| x + y).sum();
                eprintln!("REPSPAN\t{g}\t{k}\t{}\t{rs}\t{re}\t{}\t{}\t{oth}\t{med}\t{:?}", a.name, a0, b0, { let mut v: Vec<_> = replen[k][ri].iter().map(|(d, c)| (*d, c.0, c.1)).collect(); v.sort(); v });
            }
        }
        // long repeat whose length too few reads confirm: its length is not verified, so neither is the fourth field
        if let Some(x) = std::env::var("HLA_REPV").ok().or_else(|| Some("20:0:1:DRB1".to_string())).filter(|x| x != "0" && x != "off") {
            // MINLEN:FRAC[:MINSPAN[:GENES]]; MINSPAN (default 3) reads must show the allele's length; GENES comma list (default all)
            let (minlen, frac, minspan): (usize, f64, u32) = { let mut it = x.split(':'); (it.next().and_then(|v| v.parse().ok()).unwrap_or(15), it.next().and_then(|v| v.parse().ok()).unwrap_or(0.35), it.next().and_then(|v| v.parse().ok()).unwrap_or(3)) };
            let genes = x.split(':').nth(3).unwrap_or("");
            let gene_ok = genes.is_empty() || genes.split(',').any(|q| q == g);
            for (ri, &(rs, re)) in reps[k].iter().enumerate().filter(|_| gene_ok) {
                if re - rs < minlen || rs < own_s + 10 || re + 10 > own_e { continue; }
                if v.iter().any(|s| s.pos + 1 >= rs && s.pos <= re) { continue; }
                let (a0, b0) = replen[k][ri].get(&0).copied().unwrap_or((0, 0));
                let span = a0 + b0;
                if (span as f64) < frac * med as f64 || span < minspan {
                    v.push(Site { pos: rs, what: format!("repunverified{}bp", re - rs), alt: span as usize, depth: med as usize, exon: false, either: false });
                }
            }
        }
        if std::env::var("HLA_NOV20").is_err() {
            // phase conflict: reads that fit both alleles equally carry the other base where this allele's own reads do not
            for ((p, w), (cs, csh)) in alt[k].iter().filter(|_| std::env::var("HLA_PHASE").is_ok()) {
                let (ds, dsh) = (dspec[k][*p], dshared[k][*p]);
                if *p < own_s + 10 || *p + 10 > own_e || v.iter().any(|s| s.pos == *p) { continue; }
                if *cs == 0 && ds >= 5 && *csh >= 4 && (*csh as f64) >= 0.35 * dsh as f64 && !w.starts_with("del") && !w.starts_with("ins") && ds + dsh <= 2 * med {
                    v.push(Site { pos: *p, what: format!("{w}(phase)"), alt: *csh as usize, depth: (ds + dsh) as usize, exon: ex.iter().any(|&(s, e)| *p >= s && *p < e), either: true });
                }
            }
            // unsupported base: no read backs this allele here, the reads that could all prefer the other allele
            for ((p, w), n) in &altl[k] {
                let own = dspec[k][*p] + dshared[k][*p];
                if *p < own_s + 10 || *p + 10 > own_e || v.iter().any(|s| s.pos == *p) { continue; }
                if w.starts_with("del") || w.starts_with("ins") { continue; }
                // a stretch that half the reads miss (a repeat piece whose reads the mask takes away): the few own
                // reads left there are real support, so the allowance for stray reads shrinks with the depth
                let tol = if 2 * (own + dlose[k][*p]) < med && std::env::var("HLA_UNSTHIN").map_or(true, |v| v != "0") { 1 } else { (med / 8).max(2) };
                // own reads that carry the other base themselves are no support for this one
                let back = own - alt[k].get(&(*p, w.clone())).map_or(0, |c| c.0 + c.1).min(own);
                if back <= tol && *n >= 7 && (*n as f64) >= 0.7 * dlose[k][*p] as f64 && dlose[k][*p] <= 2 * med {
                    v.push(Site { pos: *p, what: format!("{w}(unsupported)"), alt: *n as usize, depth: (own + dlose[k][*p]) as usize, exon: ex.iter().any(|&(s, e)| *p >= s && *p < e), either: false });
                }
            }
        }
        if std::env::var("HLA_BREAK").is_ok() {
            // many reads cut off at the same place: a larger insertion or deletion
            let mut cl: Vec<(usize, u32)> = clipn[k].iter().map(|(p, n)| (*p, *n)).collect();
            cl.sort();
            let mut last = usize::MAX;
            for (p, _) in &cl {
                let n: u32 = cl.iter().filter(|(q, _)| *q + 3 > *p && *q < *p + 3).map(|(_, n)| *n).sum();
                let d = dspec[k][(*p).min(seqs[k].len() - 1)] + dshared[k][(*p).min(seqs[k].len() - 1)];
                if *p < own_s + 20 || *p + 20 > own_e || (last != usize::MAX && *p < last + 30) { continue; }
                if n >= 6 && (n as f64) >= 0.35 * (d + n) as f64 && d <= 2 * med {
                    v.push(Site { pos: *p, what: "break".to_string(), alt: n as usize, depth: (d + n) as usize, exon: ex.iter().any(|&(s, e)| *p >= s && *p < e), either: na == 2 });
                    last = *p;
                }
            }
        }
        if na == 2 && std::env::var("HLA_UNPH").is_ok() {
            // a sibling with the same first three fields that differs only where no read ties the base to
            // this haplotype: the base may as well be a new variant of the other allele
            let f3 = |n: &str| n.split(':').take(3).collect::<Vec<_>>().join(":");
            let me3 = f3(&a.name);
            'sib: for b in al.iter() {
                if b.name == a.name || b.name == names[1 - k] || b.genomic.len() != a.genomic.len() || f3(&b.name) != me3 { continue; }
                let mut diff = vec![];
                for i in 0..a.genomic.len() {
                    if a.genomic[i] != b.genomic[i] { diff.push(i); if diff.len() > 3 { continue 'sib; } }
                }
                if diff.is_empty() { continue; }
                if diff.iter().all(|&i| dlink[k][i] < 2 && dspec[k][i] >= 3 && dshared[k][i] <= dspec[k][i] / 3) {
                    v.push(Site { pos: diff[0], what: format!("unphased:{}", b.name), alt: dlink[k][diff[0]] as usize, depth: dspec[k][diff[0]] as usize, exon: false, either: true });
                    break;
                }
            }
        }
        if std::env::var("HLA_NOBLIND").is_err() && own_e > own_s + 20 {
            // stretches without any read: a new variant there cannot be seen, so the fourth field is not verified
            let (mut run, mut best, mut bstart, mut total) = (0usize, 0usize, 0usize, 0usize);
            for p in own_s + 10..own_e - 10 {
                if dspec[k][p] + dshared[k][p] + dlose[k][p] == 0 {
                    run += 1; total += 1;
                    if run > best { best = run; bstart = p + 1 - run; }
                } else { run = 0; }
            }
            if std::env::var("HLA_THINDBG").is_ok() { eprintln!("BLIND\t{g}\t{}\t{}\t{best}\t{total}\t{bstart}", k + 1, a.name); }
            // an allele that genomes mostly carry with a change (DRB1*09:01:02:08, 4279:T>C in 11 of 12
            // haplotypes) needs reads nearly everywhere
            let min = if crate::prior::Priors::mostly_changed(&a.name) { (*BLIND_MIN).min(60) } else { *BLIND_MIN };
            if best >= 30 && total >= min {
                v.push(Site { pos: bstart, what: format!("blind{total}bp"), alt: 0, depth: 0, exon: false, either: false });
            }
        }
        if std::env::var("HLA_THINDBG").is_ok() && own_e > own_s + 20 {
            let mut c = [0usize; 6];
            for p in own_s + 10..own_e - 10 {
                let e = dspec[k][p] as f64 + dshared[k][p] as f64 / 2.0;
                for (i, t) in [2.0, 3.0, 4.0, 5.0, 6.0, 8.0].iter().enumerate() { if e < *t { c[i] += 1; } }
            }
            eprintln!("THIN\t{g}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{med}", k + 1, a.name, c[0], c[1], c[2], c[3], c[4], c[5], own_e - own_s);
        }
        v.sort_by(|a, b| a.pos.cmp(&b.pos).then_with(|| a.what.cmp(&b.what)));
        out[k] = v;
        if na == 2 {
            for ((p, w), (cs, _)) in &alt[k] {
                if *cs > 0 { firm[k].insert((*p, w.clone()), *cs); }
            }
        }
    }
    if na == 2 && std::env::var("HLA_NOPHASE").is_err() {
        phase_shared(&mut out, &links, &firm, &own, &dspec);
    }
    if hom {
        // one allele called twice: a site carried by about half the reads belongs to one copy only
        out[1] = out[0].iter().map(|s| Site { pos: s.pos, what: s.what.clone(), alt: s.alt, depth: s.depth, exon: s.exon, either: false }).collect();
        out[0].retain(|s| s.alt as f64 >= if (s.what.starts_with("del") || s.what.starts_with("ins")) && s.what.len() >= 8 { 0.5 } else { 0.75 } * s.depth as f64);
    }
    if std::env::var("HLA_REP4").map_or(true, |v| v != "0") {
        for slot in 0..2 {
            let k = if hom { 0 } else { slot };
            // the first-described allele of a three-field group (fourth field 01) keeps the rule of
            // output.rs: against a rarer sibling a small lead is enough (HLA_F401)
            if std::env::var("HLA_F401").map_or(true, |v| v != "0") && names[k].split(':').nth(3).map_or(false, |f| f.trim_end_matches(|c: char| c.is_ascii_alphabetic()) == "01") {
                continue;
            }
            // compare the sequences as described, without the flanks borrowed from other alleles
            let own = |a: &crate::db::Allele| -> Vec<u8> { if a.extended { a.orig.clone().unwrap_or_else(|| a.genomic.clone()) } else { a.genomic.clone() } };
            let ak = if k == 0 { a0 } else { a1 };
            let xo = own(ak);
            let lo = if xo.len() >= 32 { seqs[k].windows(32).position(|w| w == &xo[..32]).unwrap_or(0) } else { 0 };
            let hi = (lo + xo.len()).min(seqs[k].len());
            let x = &seqs[k][lo..hi];
            let rmap: Vec<usize> = (0..reps[k].len()).filter(|&ri| reps[k][ri].0 >= lo && reps[k][ri].1 <= hi).collect();
            let rloc: Vec<(usize, usize)> = rmap.iter().map(|&ri| (reps[k][ri].0 - lo, reps[k][ri].1 - lo)).collect();
            for yname in rivals[slot].iter().chain(if hom { rivals[1 - slot].iter() } else { [].iter() }) {
                let Some(y) = find(yname) else { continue };
                if y.name == names[k] {
                    continue;
                }
                let dd = repeat_only_diffs(x, &own(y), &rloc).map(|v| v.into_iter().map(|(i, d)| (rmap[i], d)).collect::<Vec<_>>());
                if std::env::var("HLA_REP4DBG").is_ok() {
                    eprintln!("REP4\t{g}\t{slot}\t{}\t{}\t{}\t{}\t{:?}", names[k], y.name, x.len(), y.genomic.len(), dd);
                }
                let Some(dd) = dd else { continue };
                for (ri, d) in dd {
                    let (rs, re) = reps[k][ri];
                    let tot: u32 = replen[k][ri].values().map(|(a, b)| a + b).sum();
                    let c0 = replen[k][ri].get(&0).map_or(0, |(a, b)| a + b);
                    let cd = replen[k][ri].get(&d).map_or(0, |(a, b)| a + b);
                    if c0 >= 3 && c0 >= 3 * cd {
                        continue;
                    }
                    if out[slot].iter().any(|s| s.pos + 1 >= rs && s.pos <= re) {
                        continue;
                    }
                    out[slot].push(Site { pos: rs, what: format!("repunverified{}bp", re - rs), alt: c0 as usize, depth: tot as usize, exon: false, either: false });
                    out[slot].sort_by(|a, b| a.pos.cmp(&b.pos).then_with(|| a.what.cmp(&b.what)));
                }
            }
        }
    }
    out
}

#[cfg(test)]
mod rep_tests {
    use super::*;

    #[test]
    fn rivals_that_differ_only_in_repeat_length() {
        let x = b"ACGTTGCAAGGCTTACCGATGCATGCAGTACCGATTTTTTTTTTTTGACGATCGATCGGATCCATGCAAGTCGATCGA";
        let mut y = x.to_vec();
        y.insert(40, b'T');
        let reps = repeats(x);
        let d = repeat_only_diffs(x, &y, &reps).unwrap();
        assert_eq!(d.len(), 1);
        assert_eq!(d[0].1, 1);
        // a substitution outside a repeat: not a repeat-only difference
        let mut z = x.to_vec();
        z[60] = if z[60] == b'A' { b'C' } else { b'A' };
        assert!(repeat_only_diffs(x, &z, &reps).is_none());
        // longer at the start only: identical where both have sequence
        let mut w = b"GGGGCCCCAAAATTTT".to_vec();
        w.extend_from_slice(x);
        assert_eq!(repeat_only_diffs(x, &w, &reps), Some(vec![]));
    }
}

/// A new variant in a stretch where the two called alleles are identical is seen only in pairs that
/// fit both alleles ("either"). Such a site is listed for both alleles. This pass assigns it to one:
/// (a) a site that pairs specific to one allele carry, and that about half of the shared pairs
/// carry, belongs to that allele alone; (b) a site that shared pairs show together with an
/// assigned site (same pairs carry both, hardly any carry only one) belongs to the same allele.
/// The assigned allele keeps the site as its own, the other allele loses it.
fn phase_shared(out: &mut [Vec<Site>; 2], links: &[[(Vec<(usize, usize)>, Vec<(usize, String)>); 2]], firm: &[AHashMap<(usize, String), u32>; 2], own: &[(usize, usize); 2], dspec: &[Vec<u32>]) {
    let plain = |s: &Site| !s.what.contains('(') && !s.what.contains(':') && !s.what.starts_with("rep") && !s.what.starts_with("blind") && s.what != "break";
    // position on allele 1 of a difference seen on allele 0, from pairs that show the same differences on both
    let mut map: AHashMap<(usize, String), AHashMap<usize, u32>> = AHashMap::new();
    for l in links {
        let (d0, d1) = (&l[0].1, &l[1].1);
        if d0.len() == d1.len() && d0.iter().zip(d1.iter()).all(|(a, b)| a.1 == b.1) {
            for (a, b) in d0.iter().zip(d1.iter()) {
                *map.entry(a.clone()).or_default().entry(b.0).or_insert(0) += 1;
            }
        }
    }
    // A site seen only in pairs that fit both alleles, at a place where the other allele has no
    // sequence of its own (donor flank of an extended allele): the reads differ from the borrowed
    // flank as well, so the site says nothing about this allele.
    let mut rmap: AHashMap<(usize, String), AHashMap<usize, u32>> = AHashMap::new();
    for (k, m) in &map {
        for (p1, n) in m {
            *rmap.entry((*p1, k.1.clone())).or_default().entry(k.0).or_insert(0) += n;
        }
    }
    for k in 0..2 {
        let (m, o) = (if k == 0 { &map } else { &rmap }, own[1 - k]);
        out[k].retain(|s| {
            if !plain(s) || !s.either { return true; }
            let Some(mm) = m.get(&(s.pos, s.what.clone())) else { return true };
            let Some((&po, _)) = mm.iter().max_by_key(|(p, n)| (**n, std::cmp::Reverse(**p))) else { return true };
            po >= o.0 && po < o.1
        });
    }
    // common sites: (index in out[0], index in out[1])
    let mut common: Vec<(usize, usize)> = vec![];
    for (i, s) in out[0].iter().enumerate() {
        if !plain(s) { continue; }
        let Some(m) = map.get(&(s.pos, s.what.clone())) else { continue };
        let Some((&p1, _)) = m.iter().max_by_key(|(p, n)| (**n, std::cmp::Reverse(**p))) else { continue };
        if let Some(j) = out[1].iter().position(|t| t.pos == p1 && t.what == s.what) {
            common.push((i, j));
        }
    }
    if common.is_empty() { return; }
    let het = |s: &Site| (s.alt as f64) <= 0.75 * s.depth as f64 && (s.alt as f64) >= 0.2 * s.depth as f64;
    // owner of each common site
    let mut owner: Vec<Option<usize>> = common.iter().map(|&(i, j)| {
        let (a, b) = (&out[0][i], &out[1][j]);
        let f0 = firm[0].get(&(a.pos, a.what.clone())).copied().unwrap_or(0);
        let f1 = firm[1].get(&(b.pos, b.what.clone())).copied().unwrap_or(0);
        if f0 >= 3 && f1 == 0 && !a.either && b.either && dspec[1][b.pos] >= 3 && std::env::var("HLA_NOFIRM").is_err() {
            // the site is carried by pairs specific to allele 0, and pairs specific to allele 1 cover it
            // without it: it belongs to allele 0 even when most reads carry it (seen as "this allele" on
            // one copy and "either allele" on the other)
            Some(0)
        } else if f1 >= 3 && f0 == 0 && !b.either && a.either && dspec[0][a.pos] >= 3 && std::env::var("HLA_NOFIRM").is_err() {
            Some(1)
        } else if !(het(a) && het(b)) { None } else if f0 >= 3 && f1 == 0 { Some(0) } else if f1 >= 3 && f0 == 0 { Some(1) } else { None }
    }).collect();
    // what a shared pair shows at a site, on allele 0: Some(true) the variant, Some(false) the allele's base
    let state = |l: &[(Vec<(usize, usize)>, Vec<(usize, String)>); 2], s: &Site| -> Option<bool> {
        if !l[0].0.iter().any(|&(a, b)| s.pos >= a && s.pos < b) { return None; }
        Some(l[0].1.iter().any(|(p, w)| *p == s.pos && *w == s.what))
    };
    loop {
        let mut changed = false;
        for x in 0..common.len() {
            if owner[x].is_some() { continue; }
            let sx = &out[0][common[x].0];
            if !het(sx) || !het(&out[1][common[x].1]) { continue; }
            // pairs specific to an allele that carry the site speak against giving it to the other one
            let fx = [firm[0].contains_key(&(sx.pos, sx.what.clone())), firm[1].contains_key(&(out[1][common[x].1].pos, sx.what.clone()))];
            if fx[0] && fx[1] { continue; }
            // votes per allele from all assigned sites this one shares pairs with
            let mut cis = [0u32; 2];
            let mut trans = [0u32; 2];
            for y in 0..common.len() {
                let Some(o) = owner[y] else { continue };
                let sy = &out[0][common[y].0];
                for l in links {
                    match (state(l, sx), state(l, sy)) {
                        (Some(true), Some(true)) => cis[o] += 1,
                        (Some(a), Some(b)) if a != b => trans[o] += 1,
                        _ => {}
                    }
                }
            }
            for o in 0..2 {
                if cis[o] >= 3 && cis[1 - o] == 0 && trans[o] * 10 <= cis[o] && !fx[1 - o] {
                    owner[x] = Some(o);
                    changed = true;
                }
            }
        }
        if !changed { break; }
    }
    let mut drop: [Vec<usize>; 2] = [vec![], vec![]];
    for (x, &(i, j)) in common.iter().enumerate() {
        match owner[x] {
            Some(0) => { out[0][i].either = false; drop[1].push(j); }
            Some(1) => { out[1][j].either = false; drop[0].push(i); }
            _ => {}
        }
    }
    for k in 0..2 {
        drop[k].sort();
        for &i in drop[k].iter().rev() { out[k].remove(i); }
    }
}

/// The database allele that equals the called allele with its residual variants applied, if there
/// is one: a rare known allele outside the candidate groups (for example a null allele that differs
/// from the common one by a single intron base). Only plain substitutions are considered, all of
/// them clearly assigned to this allele, and the match must be exact over the other allele's own
/// sequence.
pub fn db_match(ctx: &Ctx, g: &str, name: &str, sites: &[Site]) -> Option<String> {
    let al = ctx.al(g);
    let a = al.iter().find(|a| a.name == name)?;
    let mut sn: Vec<(usize, u8, u8)> = vec![];
    for s in sites {
        if s.what.starts_with("blind") {
            continue;
        }
        let w = s.what.as_bytes();
        let plain = w.len() >= 3 && w[1] == b'>' && (w.len() == 3 || &s.what[3..] == "(unsupported)");
        if !plain || s.either || s.alt < 5 {
            return None;
        }
        sn.push((s.pos, w[0], w[2]));
    }
    if sn.is_empty() || sn.len() > 4 {
        return None;
    }
    let mut q = a.genomic.clone();
    for &(p, r, v) in &sn {
        if p >= q.len() || q[p] != r {
            return None;
        }
        q[p] = v;
    }
    let mut hits: Vec<&str> = vec![];
    for b in al.iter() {
        if b.imputed || b.name == a.name || b.genomic.len() != q.len() || sn.iter().any(|&(p, _, v)| b.genomic[p] != v) {
            continue;
        }
        let (s0, e0) = match (&b.orig, b.extended) {
            (Some(o), true) if o.len() >= 50 => match b.genomic.windows(o.len()).position(|w| w == o.as_slice()) {
                Some(p) => (p, p + o.len()),
                None => continue,
            },
            _ => (0, b.genomic.len()),
        };
        if sn.iter().all(|&(p, _, _)| p >= s0 && p < e0) && q[s0..e0] == b.genomic[s0..e0] {
            hits.push(b.name.as_str());
        }
    }
    hits.sort();
    hits.first().map(|x| x.to_string())
}

#[cfg(test)]
mod tests {
    use super::repeats;
    #[test]
    fn finds_runs_and_tandem_repeats() {
        let s = b"ACGTTTTTTTTTTGCACACACACACAGGATCCATG";
        let r = repeats(s);
        assert_eq!(r, vec![(3, 13), (14, 26)]);
        assert!(repeats(b"ACGTTTTTTTGCA").is_empty());
    }
}
