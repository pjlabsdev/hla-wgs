//! The comparison with the other HLA typers in README.md must show the numbers of
//! validation/results/tool_comparison_2026_12 (tables written by `hla-wgs-validate toolcmp`, run
//! times measured), so that no old number stays behind after a new measurement (rule of the PJ Labs
//! tools; kir-wgs and lpa-wgs have the same test).
const ROOT: &str = env!("CARGO_MANIFEST_DIR");
const DIR: &str = "validation/results/tool_comparison_2026_12";

fn read(p: &str) -> String {
    std::fs::read_to_string(format!("{ROOT}/{p}")).unwrap_or_else(|e| panic!("{p}: {e}"))
}

/// right and scored at a level, summed over the eight genes, for one variant of a score table
fn score(file: &str, variant: &str, level: &str) -> String {
    let (mut ok, mut n) = (0, 0);
    for l in read(&format!("{DIR}/{file}")).lines().skip(1) {
        let f: Vec<&str> = l.split('\t').collect();
        if f[0] == variant && f[4] == level {
            ok += f[5].parse::<i64>().unwrap();
            n += f[6].parse::<i64>().unwrap();
        }
    }
    assert!(n > 0, "{file}: no {variant} at {level}");
    format!("{ok} / {n}")
}

/// median wall time per sample (all steps of a run summed), samples 15 to 20 on the internal disk
fn median_time(tool: &str) -> String {
    let samples: Vec<String> = read("validation/hprc/samples_check30.txt").split_whitespace().map(String::from).collect();
    let t = read(&format!("{DIR}/times_intern.tsv"));
    let mut ls = t.lines();
    let h: Vec<&str> = ls.next().unwrap().split('\t').collect();
    let col = |k: &str| h.iter().position(|x| *x == k).unwrap();
    let rows: Vec<Vec<&str>> = ls.map(|l| l.split('\t').collect()).collect();
    let mut v: Vec<f64> = samples[14..20]
        .iter()
        .filter_map(|s| {
            let rs: Vec<&Vec<&str>> = rows.iter().filter(|r| r[col("sample")] == s && r[col("tool")] == tool && r[col("exit")] == "0").collect();
            (!rs.is_empty()).then(|| rs.iter().map(|r| r[col("wall_s")].parse::<f64>().unwrap()).sum())
        })
        .collect();
    assert_eq!(v.len(), 6, "{tool}");
    v.sort_by(f64::total_cmp);
    format!("{:.1} s", (v[2] + v[3]) / 2.0)
}

/// the cells of a row of the comparison table in README.md, without bold marks
fn row(name: &str) -> Vec<String> {
    let t = read("README.md");
    let i = t.find("| | hla-wgs | T1K 1.0.10 | HISAT-genotype").expect("README: comparison table");
    let line = t[i..].lines().find(|l| l.starts_with(&format!("| {name} |"))).unwrap_or_else(|| panic!("README: no row {name}"));
    line.trim_matches('|').split('|').skip(1).map(|c| c.trim().replace("**", "")).collect()
}

#[test]
fn comparison_table_matches_results() {
    let two = row("Two fields right");
    let f = "score_final_20_exact4.tsv";
    assert_eq!(two[0], score(f, "hla-wgs (nur freigegeben)", "2"), "two fields, hla-wgs");
    assert_eq!(two[1], score(f, "T1K", "2"), "two fields, T1K");
    assert_eq!(two[2], score(f, "HISAT-genotype", "2"), "two fields, HISAT-genotype");
    assert_eq!(two[3], score(f, "Kourami", "2"), "two fields, Kourami");
    assert!(two[4].starts_with(&score(f, "OptiType", "2")), "two fields, OptiType");
    let four = row("Four fields identical to the assembled allele");
    assert!(four[0].starts_with(&score(f, "hla-wgs (nur freigegeben)", "4")), "four fields, hla-wgs");
    assert_eq!(four[2], score(f, "HISAT-genotype", "4"), "four fields, HISAT-genotype");
    let time = row("Median wall time per sample");
    for (i, tool) in ["hla-wgs", "t1k", "hisatgenotype", "kourami", "optitype"].iter().enumerate() {
        assert_eq!(time[i], median_time(tool), "wall time, {tool}");
    }
}
