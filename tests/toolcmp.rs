//! `hla-wgs-validate toolcmp` recomputes the comparison with the other HLA typers from the raw outputs
//! in validation/results/tool_comparison_2026_12/out and must give the committed tables. The G-group
//! file of IPD-IMGT/HLA (CC BY-ND) is not in the repository, so without NOM_G the test compares
//! levels 1 to 4; with NOM_G pointing to hla_nom_g.txt of release 3.66 it compares every byte.
use std::process::Command;

const ROOT: &str = env!("CARGO_MANIFEST_DIR");

fn check(exact: bool) {
    let dir = format!("{ROOT}/validation/results/tool_comparison_2026_12");
    let mut c = Command::new(env!("CARGO_BIN_EXE_hla-wgs-validate"));
    c.arg("toolcmp").arg(&dir);
    if exact {
        c.arg("--exact4");
    }
    let out = c.output().unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let got = String::from_utf8(out.stdout).unwrap();
    let want = std::fs::read_to_string(format!("{dir}/score_final_20{}.tsv", if exact { "_exact4" } else { "" })).unwrap();
    if std::env::var("NOM_G").is_ok() {
        assert_eq!(got, want);
        return;
    }
    // without the G-group file no G row may count a judged call
    for l in got.lines().skip(1).filter(|l| l.split('\t').nth(4) == Some("G")) {
        assert_eq!(l.split('\t').nth(6), Some("0"), "G level scored without NOM_G: {l}");
    }
    let keep = |t: &str| t.lines().filter(|l| l.split('\t').nth(4) != Some("G")).map(String::from).collect::<Vec<_>>();
    let (g, w) = (keep(&got), keep(&want));
    assert_eq!(g.len(), w.len());
    for (a, b) in g.iter().zip(&w) {
        assert_eq!(a, b);
    }
}

#[test]
fn nearest_name_table() {
    check(false);
}

#[test]
fn exact_four_field_table() {
    check(true);
}
