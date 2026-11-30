//! Measured error rates of released calls, per gene and number of fields.
//!
//! Input: the per-copy observations that `eval23` writes with `HLA_OBS=FILE` (one line per judged
//! candidate copy and field: lead, right, released). The first set is the development set, the
//! others are the held-out sets. Output (in OUTDIR):
//! - `error_by_gene.tsv`: all sets pooled, released calls and how many were wrong, with the 95 %
//!   Wilson interval; this table is what the program reports with every released call;
//! - `heldout_check.tsv`: the same from the development set alone against the held-out sets, to
//!   show whether a rate measured on one set holds on another;
//! - `lead_bins.tsv`: released calls and errors by lead, to show whether the lead predicts errors.
use crate::common::*;

pub fn wilson(k: u64, n: u64) -> (f64, f64) {
    if n == 0 {
        return (0.0, 1.0);
    }
    let (z, n, p) = (1.959964f64, n as f64, k as f64 / n as f64);
    let d = 1.0 + z * z / n;
    let c = p + z * z / (2.0 * n);
    let h = z * (p * (1.0 - p) / n + z * z / (4.0 * n * n)).sqrt();
    (((c - h) / d).max(0.0), ((c + h) / d).min(1.0))
}

struct Row {
    gene: String,
    k: usize,
    margin: f64,
    right: bool,
    released: bool,
}

fn load(f: &str) -> Vec<Row> {
    read(f)
        .lines()
        .skip(1)
        .filter_map(|l| {
            let r: Vec<&str> = l.split('\t').collect();
            (r.len() >= 6).then(|| Row { gene: r[1].to_string(), k: r[2].parse().unwrap_or(0), margin: r[3].parse().unwrap_or(f64::NAN), right: r[4] == "1", released: r[5] == "1" })
        })
        .collect()
}

/// (gene, fields) -> (released, wrong), with "ALL" per field
fn count(rows: &[&Row]) -> std::collections::BTreeMap<(String, usize), (u64, u64)> {
    let mut m = std::collections::BTreeMap::new();
    for r in rows.iter().filter(|r| r.released) {
        for g in [r.gene.as_str(), "ALL"] {
            let e = m.entry((g.to_string(), r.k)).or_insert((0u64, 0u64));
            e.0 += 1;
            e.1 += (!r.right) as u64;
        }
    }
    m
}

fn pc(x: f64) -> String {
    format!("{:.2}", 100.0 * x)
}

pub fn run(out: &str, sets: &[&str]) {
    let sets: Vec<(String, Vec<Row>)> = sets
        .iter()
        .map(|s| {
            let Some((n, f)) = s.split_once('=') else {
                eprintln!("calib: NAME=OBS.tsv expected, got {s}");
                std::process::exit(2)
            };
            (n.to_string(), load(f))
        })
        .collect();
    std::fs::create_dir_all(out).ok();
    let all: Vec<&Row> = sets.iter().flat_map(|(_, r)| r.iter()).collect();
    let dev: Vec<&Row> = sets[0].1.iter().collect();
    let held: Vec<&Row> = sets[1..].iter().flat_map(|(_, r)| r.iter()).collect();
    let names: Vec<String> = sets.iter().map(|(n, _)| n.clone()).collect();

    let mut t = format!("# released calls and wrong ones, sets {} pooled; 95 % Wilson interval in percent\ngene\tfields\treleased\twrong\twrong_pct\tlow_pct\thigh_pct\n", names.join(", "));
    let ca = count(&all);
    for ((g, k), (n, w)) in &ca {
        let (lo, hi) = wilson(*w, *n);
        t += &format!("{g}\t{k}\t{n}\t{w}\t{}\t{}\t{}\n", pc(*w as f64 / *n as f64), pc(lo), pc(hi));
    }
    std::fs::write(format!("{out}/error_by_gene.tsv"), &t).unwrap();

    let (cd, ch) = (count(&dev), count(&held));
    let mut h = format!("# development set {} against held-out sets {}\ngene\tfields\tdev_released\tdev_wrong\tdev_low_pct\tdev_high_pct\theld_released\theld_wrong\theld_wrong_pct\theld_not_above_dev_high\n", names[0], names[1..].join(", "));
    let (mut inside, mut total) = (0, 0);
    for ((g, k), (n, w)) in &cd {
        let (hn, hw) = ch.get(&(g.clone(), *k)).copied().unwrap_or((0, 0));
        if hn == 0 {
            continue;
        }
        let (lo, hi) = wilson(*w, *n);
        let hr = hw as f64 / hn as f64;
        // a rate measured on one set is a promise about others when the held-out rate is not above
        // the upper end of the development interval
        let ok = hr <= hi;
        if g != "ALL" {
            total += 1;
            inside += ok as usize;
        }
        h += &format!("{g}\t{k}\t{n}\t{w}\t{}\t{}\t{hn}\t{hw}\t{}\t{}\n", pc(lo), pc(hi), pc(hr), if ok { "yes" } else { "no" });
    }
    std::fs::write(format!("{out}/heldout_check.tsv"), &h).unwrap();

    let edges = [f64::NEG_INFINITY, 4.0, 6.0, 8.0, 10.0, 15.0, 20.0, 30.0, 50.0, f64::INFINITY];
    let mut b = String::from("# released calls by their lead at that field, all sets pooled\nfields\tlead_from\tlead_to\treleased\twrong\twrong_pct\tlow_pct\thigh_pct\n");
    for k in 2..=4 {
        for e in edges.windows(2) {
            let sel: Vec<&&Row> = all.iter().filter(|r| r.released && r.k == k && r.margin >= e[0] && r.margin < e[1]).collect();
            if sel.is_empty() {
                continue;
            }
            let (n, w) = (sel.len() as u64, sel.iter().filter(|r| !r.right).count() as u64);
            let (lo, hi) = wilson(w, n);
            let f = |x: f64| if x.is_finite() { format!("{x}") } else { "-".into() };
            b += &format!("{k}\t{}\t{}\t{n}\t{w}\t{}\t{}\t{}\n", f(e[0]), f(e[1]), pc(w as f64 / n as f64), pc(lo), pc(hi));
        }
    }
    std::fs::write(format!("{out}/lead_bins.tsv"), &b).unwrap();
    println!("{t}");
    println!("held-out rate not above the upper end of the development interval: {inside} of {total} gene/field rows");
}
