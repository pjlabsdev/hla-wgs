//! A CRAM decodes without reference FASTA through the reference built into the program
//! (refpack.rs) and gives the same reads as with the FASTA. The test file holds 253 records of the
//! 1000 Genomes 30x CRAM of HG00438 (GRCh38 chr6:29,942,000-29,944,000 and three HLA-A contigs,
//! re-compressed with samtools 1.21); the expected MD5 is that of `hla-wgs extract` with the
//! GRCh38 FASTA (Homo_sapiens_assembly38.fasta), which is too large for the repository.
use md5::{Digest, Md5};

fn extract(supp: &str) -> (String, String) {
    let dir = env!("CARGO_MANIFEST_DIR");
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_hla-wgs"))
        .args(["extract", &format!("{dir}/tests/data/hla_a_hg00438.cram")])
        .env("HLA_SUPP", supp)
        .output()
        .unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let md5: String = Md5::digest(&out.stdout).iter().map(|b| format!("{b:02x}")).collect();
    (md5, String::from_utf8_lossy(&out.stderr).into_owned())
}

#[test]
fn cram_without_fasta_gives_the_reads_of_the_fasta() {
    let (md5, log) = extract("0");
    assert_eq!(md5, "94dcb0a5a906059f1f5a3ccfa1b86efa");
    assert!(log.contains("253 records, 36 pairs, 165 unpaired"));
}

/// two pairs have a mate whose primary record is not in the file; its supplementary record on an
/// HLA contig holds the whole read
#[test]
fn supplementary_records_complete_pairs() {
    let (md5, log) = extract("1");
    assert_eq!(md5, "ad966b97b74d1a2f544eac5c3aa939d9");
    assert!(log.contains("253 records, 38 pairs, 164 unpaired"));
    assert!(log.contains("2 pairs completed from supplementary records"));
}
