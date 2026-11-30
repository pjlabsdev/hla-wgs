//! `hla-wgs kir-ligands HLA.json KIR.json OUTPREFIX`: which killer-cell immunoglobulin-like
//! receptors (KIR, from kir-wgs) of a genome meet one of their HLA ligands (from hla-wgs) in the
//! same genome.
//!
//! Natural killer cells are inhibited through KIR that bind self HLA class I ("licensing"); an
//! inhibitory KIR without its ligand leaves the cell unlicensed, and a donor KIR without a ligand in
//! the recipient can drive alloreactivity. Pairs used (receptor: ligand), from the literature
//! cited in the output:
//! - KIR2DL1, KIR2DS1: HLA-C group C2 (lysine 80)
//! - KIR2DL2, KIR2DL3: HLA-C group C1 (asparagine 80); KIR2DL2 binds C2 weakly as well
//! - KIR3DL1: Bw4 on HLA-B or HLA-A (isoleucine 80 binds more strongly than threonine 80)
//! - KIR3DS1: Bw4 with isoleucine 80 (reported, binding weak or peptide-dependent)
//! - KIR3DL2: HLA-A3 and HLA-A11 (allele groups A*03 and A*11)
//! - KIR2DS2: HLA-A*11
//! - KIR2DL4: HLA-G
//! - NKG2A (not a KIR, every genome): HLA-E presenting HLA class I leader peptides; with HLA-B
//!   -21M the HLA-B leader adds to that supply (Horowitz et al. 2016)
//!
//! A ligand counts only when the HLA call is certain to two fields (the protein); a receptor
//! counts when kir-wgs reports at least one copy of the gene.
use serde_json::{json, Value};

const REFS: &[(&str, &str)] = &[
    ("parham2005", "Parham P. MHC class I molecules and KIRs in human history, health and survival. Nat Rev Immunol. 2005;5:201-214."),
    ("boudreau2017", "Boudreau JE, Hsu KC. Natural killer cell education and the response to infection and cancer therapy: stay tuned. Trends Immunol. 2018;39:222-239."),
    ("hansasuta2004", "Hansasuta P, et al. Recognition of HLA-A3 and HLA-A11 by KIR3DL2 is peptide-specific. Eur J Immunol. 2004;34:1673-1679."),
    ("liu2014", "Liu J, Xiao Z, Ko HL, Shen M, Ren EC. Activating killer cell immunoglobulin-like receptor 2DS2 binds to HLA-A*11. Proc Natl Acad Sci USA. 2014;111:2662-2667."),
    ("rajagopalan2006", "Rajagopalan S, et al. Activation of NK cell cytokine production by KIR2DL4 and HLA-G. PLoS Biol. 2006;4:e9."),
    ("horowitz2016", "Horowitz A, et al. Class I HLA haplotypes form two schools that educate NK cells in different ways. Sci Immunol. 2016;1:eaag1672."),
];

struct Pair {
    receptor: &'static str,
    kind: &'static str,
    ligand: &'static str,
    strength: &'static str,
    refs: &'static str,
}

const PAIRS: &[Pair] = &[
    Pair { receptor: "KIR2DL1", kind: "inhibitory", ligand: "C2", strength: "strong", refs: "parham2005" },
    Pair { receptor: "KIR2DS1", kind: "activating", ligand: "C2", strength: "weak", refs: "parham2005" },
    Pair { receptor: "KIR2DL2", kind: "inhibitory", ligand: "C1", strength: "strong", refs: "parham2005" },
    Pair { receptor: "KIR2DL2", kind: "inhibitory", ligand: "C2", strength: "weak", refs: "parham2005" },
    Pair { receptor: "KIR2DL3", kind: "inhibitory", ligand: "C1", strength: "strong", refs: "parham2005" },
    Pair { receptor: "KIR3DL1", kind: "inhibitory", ligand: "Bw4-80I", strength: "strong", refs: "parham2005,boudreau2017" },
    Pair { receptor: "KIR3DL1", kind: "inhibitory", ligand: "Bw4-80T", strength: "weak", refs: "parham2005,boudreau2017" },
    Pair { receptor: "KIR3DS1", kind: "activating", ligand: "Bw4-80I", strength: "reported", refs: "parham2005" },
    Pair { receptor: "KIR3DL2", kind: "inhibitory", ligand: "A3/A11", strength: "peptide-dependent", refs: "hansasuta2004" },
    Pair { receptor: "KIR2DS2", kind: "activating", ligand: "A*11", strength: "peptide-dependent", refs: "liu2014" },
    Pair { receptor: "KIR2DL4", kind: "activating", ligand: "HLA-G", strength: "reported", refs: "rajagopalan2006" },
];

/// HLA ligands of the genome: ligand -> alleles that carry it (certain to two fields)
fn hla_ligands(h: &Value) -> Vec<(String, String)> {
    let mut v = vec![];
    for g in h["genes"].as_array().into_iter().flatten() {
        let gene = g["gene"].as_str().unwrap_or("");
        let n = g["copies"].as_u64().unwrap_or(2) as usize;
        for a in g["alleles"].as_array().into_iter().flatten().take(n.max(1)) {
            if a["resolution"].as_u64().unwrap_or(0) < 2 {
                continue;
            }
            let name = a["safe_call"].as_str().unwrap_or("").to_string();
            let two = name.split(':').take(2).collect::<Vec<_>>().join(":");
            if let Some(l) = a["ligand"].as_str() {
                if l != "Bw6" {
                    v.push((l.to_string(), name.clone()));
                }
            }
            if gene == "A" && (two.starts_with("A*03:") || two.starts_with("A*11:")) {
                v.push(("A3/A11".into(), name.clone()));
            }
            if two.starts_with("A*11:") {
                v.push(("A*11".into(), name.clone()));
            }
            if gene == "G" {
                v.push(("HLA-G".into(), name.clone()));
            }
        }
    }
    v
}

/// KIR genes with at least one copy: gene -> (copies, certain names)
fn kir_genes(k: &Value) -> Vec<(String, usize, Vec<String>)> {
    let mut v: Vec<(String, usize, Vec<String>)> = vec![];
    for c in k["copies"].as_array().into_iter().flatten() {
        let gene = c["gene"].as_str().unwrap_or("").to_string();
        if gene.is_empty() || gene == "-" {
            continue;
        }
        let name = c["certain"].as_str().unwrap_or("").to_string();
        match v.iter_mut().find(|x| x.0 == gene) {
            Some(x) => {
                x.1 += 1;
                x.2.push(name);
            }
            None => v.push((gene, 1, vec![name])),
        }
    }
    v
}

/// HLA genes whose alleles are not all certain to two fields (so a missing ligand is not known
/// to be missing)
fn unsure_genes(h: &Value) -> Vec<String> {
    let mut v = vec![];
    for g in h["genes"].as_array().into_iter().flatten() {
        let n = g["copies"].as_u64().unwrap_or(2) as usize;
        let al: Vec<&Value> = g["alleles"].as_array().into_iter().flatten().take(n).collect();
        if al.len() < n || al.iter().any(|a| a["resolution"].as_u64().unwrap_or(0) < 2 || (g["gene"] == "C" && a["ligand"].is_null())) {
            v.push(g["gene"].as_str().unwrap_or("").to_string());
        }
    }
    v
}

/// HLA genes that can carry a ligand
fn ligand_genes(l: &str) -> &'static [&'static str] {
    match l {
        "C1" | "C2" => &["C"],
        "Bw4-80I" | "Bw4-80T" => &["A", "B"],
        "A3/A11" | "A*11" => &["A"],
        "HLA-G" => &["G"],
        _ => &[],
    }
}

pub fn combine(h: &Value, k: &Value) -> Value {
    let lig = hla_ligands(h);
    let unsure = unsure_genes(h);
    let typed: Vec<&str> = h["genes"].as_array().into_iter().flatten().filter_map(|g| g["gene"].as_str()).collect();
    let kir = kir_genes(k);
    let mut pairs = vec![];
    for p in PAIRS {
        let r = kir.iter().find(|x| x.0 == p.receptor);
        let l: Vec<&String> = lig.iter().filter(|x| x.0 == p.ligand).map(|x| &x.1).collect();
        // without a ligand found, its absence is known only if every allele of the genes that
        // could carry it is certain to two fields
        let gs = ligand_genes(p.ligand);
        let absent_known = gs.iter().all(|g| typed.contains(g) && !unsure.iter().any(|u| u == g));
        let state = match (r.is_some(), !l.is_empty(), absent_known) {
            (true, true, _) => "receptor and ligand",
            (true, false, true) => "receptor without ligand",
            (true, false, false) => "receptor, ligand unknown",
            (false, true, _) => "ligand without receptor",
            (false, false, true) => "neither",
            (false, false, false) => "no receptor, ligand unknown",
        };
        pairs.push(json!({
            "receptor": p.receptor, "kind": p.kind, "ligand": p.ligand, "strength": p.strength,
            "receptor_copies": r.map_or(0, |x| x.1), "receptor_alleles": r.map(|x| x.2.clone()).unwrap_or_default(),
            "ligand_alleles": l, "state": state, "refs": p.refs.split(',').collect::<Vec<_>>(),
        }));
    }
    // inhibitory KIR that meet a ligand (licensed) and those that do not
    let inh: Vec<&str> = PAIRS.iter().filter(|p| p.kind == "inhibitory").map(|p| p.receptor).collect::<std::collections::BTreeSet<_>>().into_iter().collect();
    let mut licensed = vec![];
    let mut unlicensed = vec![];
    let mut unknown = vec![];
    for r in inh {
        if !kir.iter().any(|x| x.0 == r) {
            continue;
        }
        let met = pairs.iter().any(|p| p["receptor"] == r && p["state"] == "receptor and ligand" && p["strength"] != "weak");
        let open = pairs.iter().any(|p| p["receptor"] == r && p["state"] == "receptor, ligand unknown" && p["strength"] != "weak");
        if met {
            licensed.push(r)
        } else if open {
            unknown.push(r)
        } else {
            unlicensed.push(r)
        }
    }
    let b21: Vec<String> = h["genes"]
        .as_array()
        .into_iter()
        .flatten()
        .filter(|g| g["gene"] == "B")
        .flat_map(|g| g["alleles"].as_array().cloned().unwrap_or_default())
        .take(2)
        .filter_map(|a| a["leader_m21"].as_str().map(|x| x.to_string()))
        .collect();
    let b21s = if b21.len() == 2 { let mut x = b21.clone(); x.sort(); format!("{}/{}", x[0], x[1]) } else { "unknown".into() };
    json!({
        "schema": "hla-wgs.kir-ligands.v1",
        "hla_sample": h["sample"], "kir_sample": k["sample"],
        "hla_version": h["version"], "kir_version": k["version"],
        "pairs": pairs,
        "inhibitory_kir_with_strong_ligand": licensed,
        "inhibitory_kir_without_strong_ligand": unlicensed,
        "inhibitory_kir_ligand_unknown": unknown,
        "hla_b_m21": b21s,
        "hla_b_m21_note": "-21M/M or M/T: HLA-B leader feeds HLA-E for NKG2A; T/T: education mainly through KIR (Horowitz et al. 2016)",
        "references": REFS.iter().map(|(k, v)| json!({"key": k, "text": v})).collect::<Vec<_>>(),
        "note": "Research use only. Ligand groups follow from the HLA protein (certain to two fields); KIR presence from kir-wgs copy numbers. Binding strength varies with allele and peptide.",
    })
}

fn text(r: &Value) -> String {
    let mut o = String::from("receptor\tkind\tligand\tstrength\treceptor_copies\tligand_alleles\tstate\n");
    for p in r["pairs"].as_array().into_iter().flatten() {
        let la: Vec<&str> = p["ligand_alleles"].as_array().into_iter().flatten().filter_map(|x| x.as_str()).collect();
        o += &format!("{}\t{}\t{}\t{}\t{}\t{}\t{}\n", p["receptor"].as_str().unwrap_or(""), p["kind"].as_str().unwrap_or(""), p["ligand"].as_str().unwrap_or(""), p["strength"].as_str().unwrap_or(""), p["receptor_copies"], if la.is_empty() { "-".into() } else { la.join(",") }, p["state"].as_str().unwrap_or(""));
    }
    o
}

pub fn run(a: &[String]) {
    let usage = "usage: hla-wgs kir-ligands HLA.json KIR.json OUTPREFIX";
    let (Some(hf), Some(kf), Some(out)) = (a.first(), a.get(1), a.get(2)) else { crate::errors::fail("HW-E001", usage) };
    let load = |f: &str| -> Value {
        let t = std::fs::read_to_string(f).unwrap_or_else(|e| crate::errors::fail("HW-E021", &format!("cannot read {f}: {e}")));
        serde_json::from_str(&t).unwrap_or_else(|e| crate::errors::fail("HW-E021", &format!("{f} is not a result file: {e}")))
    };
    let (h, k) = (load(hf), load(kf));
    if h["genes"].as_array().is_none() {
        crate::errors::fail("HW-E021", &format!("{hf} is not an hla-wgs result (PREFIX.json)"));
    }
    if k["schema"].as_str() != Some("genome.kir.v1") {
        crate::errors::fail("HW-E021", &format!("{kf} is not a kir-wgs result (schema genome.kir.v1)"));
    }
    let r = combine(&h, &k);
    let w = |f: String, s: String| std::fs::write(&f, s).unwrap_or_else(|e| crate::errors::fail("HW-E020", &format!("cannot write {f}: {e}")));
    w(format!("{out}.kir-ligands.json"), serde_json::to_string_pretty(&r).unwrap());
    let t = text(&r);
    w(format!("{out}.kir-ligands.tsv"), t.clone());
    print!("{t}");
    println!("inhibitory KIR with a strong ligand: {}", r["inhibitory_kir_with_strong_ligand"].as_array().map(|v| v.iter().filter_map(|x| x.as_str()).collect::<Vec<_>>().join(", ")).unwrap_or_default());
    println!("inhibitory KIR without a strong ligand: {}", r["inhibitory_kir_without_strong_ligand"].as_array().map(|v| v.iter().filter_map(|x| x.as_str()).collect::<Vec<_>>().join(", ")).unwrap_or_default());
    println!("HLA-B -21: {}", r["hla_b_m21"].as_str().unwrap_or(""));
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pairs_from_both_results() {
        let h = json!({"genes": [
            {"gene": "A", "copies": 2, "alleles": [
                {"safe_call": "A*11:01:01:01", "resolution": 4, "ligand": null},
                {"safe_call": "A*24:02", "resolution": 2, "ligand": "Bw4-80I"}]},
            {"gene": "B", "copies": 2, "alleles": [
                {"safe_call": "B*07:02:01", "resolution": 3, "ligand": "Bw6", "leader_m21": "M"},
                {"safe_call": "B*44:02", "resolution": 2, "ligand": "Bw4-80T", "leader_m21": "T"}]},
            {"gene": "C", "copies": 2, "alleles": [
                {"safe_call": "C*07:02:01", "resolution": 3, "ligand": "C1"},
                {"safe_call": "C*05", "resolution": 1, "ligand": null}]}]});
        let k = json!({"schema": "genome.kir.v1", "copies": [
            {"gene": "KIR2DL1", "certain": "KIR2DL1*003"},
            {"gene": "KIR2DL3", "certain": "KIR2DL3*001"},
            {"gene": "KIR3DL1", "certain": "KIR3DL1*001"},
            {"gene": "KIR3DL2", "certain": "KIR3DL2*001"},
            {"gene": "KIR3DL2", "certain": "KIR3DL2*002"}]});
        let r = combine(&h, &k);
        let st = |rec: &str, lig: &str| r["pairs"].as_array().unwrap().iter().find(|p| p["receptor"] == rec && p["ligand"] == lig).unwrap()["state"].as_str().unwrap().to_string();
        assert_eq!(st("KIR2DL1", "C2"), "receptor, ligand unknown", "C*05 is certain to one field only");
        assert_eq!(st("KIR2DL4", "HLA-G"), "no receptor, ligand unknown", "HLA-G not in the result");
        assert_eq!(st("KIR2DL3", "C1"), "receptor and ligand");
        assert_eq!(st("KIR3DL1", "Bw4-80I"), "receptor and ligand");
        assert_eq!(st("KIR3DL2", "A3/A11"), "receptor and ligand");
        assert_eq!(st("KIR2DS2", "A*11"), "ligand without receptor");
        assert_eq!(r["inhibitory_kir_with_strong_ligand"], json!(["KIR2DL3", "KIR3DL1", "KIR3DL2"]));
        assert_eq!(r["inhibitory_kir_without_strong_ligand"], json!([]));
        assert_eq!(r["inhibitory_kir_ligand_unknown"], json!(["KIR2DL1"]));
        assert_eq!(r["hla_b_m21"], "M/T");
    }
}
