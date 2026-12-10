//! `PREFIX.details.json` (schema `genome.hla.details.v1`): the measurements behind the result, for
//! the box plots of the result page. A file of its own, so that `PREFIX.json` (schema
//! `genome.hla.v1`, shipped since 1.0.0) stays unchanged.
use serde_json::{Value, json};

pub const SCHEMA: &str = "genome.hla.details.v1";

/// the value at share p of the sorted values, linear between neighbours (the usual quantile)
pub fn quantile(v: &[f64], p: f64) -> f64 {
    let h = (v.len() - 1) as f64 * p;
    let lo = h.floor() as usize;
    let hi = (lo + 1).min(v.len() - 1);
    v[lo] + (h - lo as f64) * (v[hi] - v[lo])
}

/// a box plot after Tukey from sorted values: lower whisker, 25 %, median, 75 %, upper whisker;
/// the whiskers end at the furthest value within 1.5 x the interquartile range of the box
pub fn tukey(v: &[f64]) -> [f64; 5] {
    let (q1, md, q3) = (quantile(v, 0.25), quantile(v, 0.5), quantile(v, 0.75));
    let r = 1.5 * (q3 - q1);
    let lo = v.iter().copied().find(|&x| x >= q1 - r).unwrap_or(q1);
    let hi = v.iter().rev().copied().find(|&x| x <= q3 + r).unwrap_or(q3);
    [lo.min(q1), q1, md, q3, hi.max(q3)]
}

fn r1(x: f64) -> f64 {
    (x * 10.0).round() / 10.0
}

/// one series as n, box after Tukey and the number of values outside the whiskers
pub fn series(d: &[u32]) -> Value {
    if d.is_empty() {
        return json!({"n": 0, "box": Value::Null, "outside": 0});
    }
    let mut v: Vec<f64> = d.iter().map(|&x| x as f64).collect();
    v.sort_by(|a, b| a.total_cmp(b));
    let b = tukey(&v);
    let outside = v.iter().filter(|&&x| x < b[0] || x > b[4]).count();
    json!({"n": v.len(), "box": b.map(r1), "outside": outside})
}

/// everything the page shows beyond PREFIX.json: the reads per exon position of every called allele
pub fn build(depth: &[crate::novel::ExonDepth]) -> Value {
    let rows: Vec<Value> = depth
        .iter()
        .map(|(g, slot, allele, both, d)| {
            let mut s = series(d);
            s["gene"] = json!(g);
            s["slot"] = json!(slot + 1);
            s["allele"] = json!(allele);
            s["both_slots"] = json!(both);
            s
        })
        .collect();
    json!({"schema": SCHEMA, "version": env!("CARGO_PKG_VERSION"), "exon_depth": rows})
}

/// PREFIX.details.json if it is there (results before 1.4.0 have none: the page then has no box plots)
pub fn load(prefix: &str) -> Option<Value> {
    let v: Value = serde_json::from_str(&std::fs::read_to_string(format!("{prefix}.details.json")).ok()?).ok()?;
    (v["schema"] == SCHEMA).then_some(v)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// quartiles interpolated, whiskers at the furthest value within 1.5 x the box
    #[test]
    fn box_after_tukey() {
        assert_eq!(tukey(&[1.0, 2.0, 2.0, 2.0, 2.0, 3.0, 9.0]), [2.0, 2.0, 2.0, 2.5, 3.0]);
        let s = series(&[20, 20, 20, 20, 20, 30, 90]);
        assert_eq!(s["n"], 7);
        assert_eq!(s["box"], json!([20.0, 20.0, 20.0, 25.0, 30.0]));
        assert_eq!(s["outside"], 1);
        let d = build(&[("A".into(), 0, "A*01:01:01:01".into(), true, vec![5, 6, 7])]);
        assert_eq!(d["exon_depth"][0]["slot"], 1);
        assert_eq!(d["exon_depth"][0]["both_slots"], true);
        assert_eq!(series(&[])["box"], Value::Null);
    }
}
