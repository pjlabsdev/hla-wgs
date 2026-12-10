//! A CRAM decodes without reference FASTA through the reference built into the program
//! (refpack.rs) and gives the same reads as with the FASTA. The test file holds 253 records of the
//! 1000 Genomes 30x CRAM of HG00438 (GRCh38 chr6:29,942,000-29,944,000 and three HLA-A contigs,
//! re-compressed with samtools 1.21); the expected MD5 is that of `hla-wgs extract` with the
//! GRCh38 FASTA (Homo_sapiens_assembly38.fasta), which is too large for the repository.
use md5::{Digest, Md5};

#[test]
fn cram_without_fasta_gives_the_reads_of_the_fasta() {
    let dir = env!("CARGO_MANIFEST_DIR");
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_hla-wgs"))
        .args(["extract", &format!("{dir}/tests/data/hla_a_hg00438.cram")])
        .output()
        .unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let md5: String = Md5::digest(&out.stdout).iter().map(|b| format!("{b:02x}")).collect();
    assert_eq!(md5, "94dcb0a5a906059f1f5a3ccfa1b86efa");
    assert!(String::from_utf8_lossy(&out.stderr).contains("253 records, 36 pairs, 165 unpaired"));
}
