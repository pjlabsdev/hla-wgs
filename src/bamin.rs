//! Direct BAM/CRAM input: read the MHC window, the MHC ALT and HLA-* contigs and all unplaced
//! unmapped reads through the index, drop secondary records, pair mates by name and hand complete
//! pairs (sequencing orientation) to stage 0. Same read set as `samtools view -M -L regions` +
//! `samtools view '*'` | `view -F 0x900` | collate | fastq, plus the pairs of which a primary
//! record lies outside the regions but a whole supplementary record inside (see `Extra`).
use crate::util::Fq;
use ahash::AHashMap;
use noodles::sam::alignment::record::Flags;
use std::sync::mpsc::SyncSender;

const MHC_ALTS: [&str; 16] = [
    "chr6_GL000250v2_alt", "chr6_GL000251v2_alt", "chr6_GL000252v2_alt", "chr6_GL000253v2_alt",
    "chr6_GL000254v2_alt", "chr6_GL000255v2_alt", "chr6_GL000256v2_alt", "chr6_GL383533v1_alt",
    "chr6_KB021644v2_alt", "chr6_KI270758v1_alt", "chr6_KI270797v1_alt", "chr6_KI270798v1_alt",
    "chr6_KI270799v1_alt", "chr6_KI270800v1_alt", "chr6_KI270801v1_alt", "chr6_KI270802v1_alt",
];
const GRCH38_CHR6: usize = 170_805_979;
const GRCH37_CHR6: usize = 171_115_067;

/// assembly of the BAM/CRAM that is read, from the length of chr6 in its header (for the head of
/// the result page; hla-wgs maps the reads to its own panel, so nothing is converted)
pub static ASSEMBLY: std::sync::OnceLock<&'static str> = std::sync::OnceLock::new();

fn note_assembly(refs: &[(String, usize)]) {
    let Some(&(_, len)) = refs.iter().find(|(n, _)| n == "chr6" || n == "6") else { return };
    let a = match len {
        GRCH38_CHR6 => "GRCh38",
        GRCH37_CHR6 => "GRCh37",
        _ => return,
    };
    if ASSEMBLY.set(a).is_ok() {
        crate::runlog::decision("read_input", "assembly", a, "length of chr6 in the file header", serde_json::json!({"chr6_length": len}));
    }
}

/// regions to query, as "name:start-end" strings (1-based, inclusive)
pub fn regions(refs: &[(String, usize)]) -> Vec<String> {
    let mut out = vec![];
    for (name, len) in refs {
        let n = name.as_str();
        if n == "chr6" || n == "6" {
            let (s, e) = match *len {
                GRCH38_CHR6 => (28_510_120, 33_480_577),
                GRCH37_CHR6 => (28_477_797, 33_448_354),
                _ => crate::errors::fail(
                    "HW-E019",
                    &format!("{n} has length {len}, neither GRCh38 ({GRCH38_CHR6}) nor GRCh37 ({GRCH37_CHR6}): the input is aligned to another assembly"),
                ),
            };
            out.push(format!("{n}:{s}-{e}"));
        } else if n.starts_with("HLA-") || MHC_ALTS.contains(&n) || MHC_ALTS.iter().any(|a| a.strip_prefix("chr") == Some(n)) {
            out.push(format!("{n}:1-{len}"));
        }
    }
    out.dedup();
    out
}

/// Places outside the MHC where bwa puts reads of the HLA genes when the reference has no ALT contigs:
/// decoy contigs that hold pieces of other MHC haplotypes, and copies of intronic repeats on other
/// chromosomes. Computed by aligning error-free read pairs from the IPD-IMGT/HLA genomic sequences and
/// from HPRC assemblies to GRCh38 without ALT contigs plus hs38d1 (docs/manual/places.md); lines
/// `contig length start end`, 1-based, inclusive.
/// The GRCh37 list is made the same way with hs37d5; the contig lengths tell the two assemblies apart.
static PLACES: [&str; 2] = [include_str!("../data/places_grch38.tsv"), include_str!("../data/places_grch37.tsv")];

/// the places of `PLACES` as query strings, for a file without MHC ALT contigs. With them the
/// supplementary records hold these reads already (see `Extra`). HLA_PLACES=0: off
pub fn places(refs: &[(String, usize)]) -> Vec<String> {
    if std::env::var("HLA_PLACES").map_or(false, |v| v == "0")
        || !refs.iter().any(|(n, l)| (n == "chr6" || n == "6") && [GRCH38_CHR6, GRCH37_CHR6].contains(l))
        || refs.iter().any(|(n, _)| MHC_ALTS.contains(&n.as_str()))
    {
        return vec![];
    }
    let len: AHashMap<&str, usize> = refs.iter().map(|(n, l)| (n.as_str(), *l)).collect();
    place_lines()
        .filter_map(|(n, l, s, e)| {
            let chr = format!("chr{n}");
            let m = [n, n.strip_prefix("chr").unwrap_or(n), &chr].into_iter().find(|m| len.get(m) == Some(&l))?.to_string();
            Some(format!("{m}:{s}-{e}"))
        })
        .collect()
}

/// contig, its length, start, end
pub fn place_lines() -> impl Iterator<Item = (&'static str, usize, usize, usize)> {
    PLACES.iter().flat_map(|x| x.lines()).filter(|l| !l.starts_with('#')).filter_map(|l| {
        let mut f = l.split('\t');
        let n = f.next()?;
        let mut num = || f.next()?.parse::<usize>().ok();
        Some((n, num()?, num()?, num()?))
    })
}

fn revcomp_into(s: &[u8]) -> Vec<u8> {
    crate::util::revcomp(s)
}

struct Pairer {
    open: AHashMap<Vec<u8>, [Option<(Vec<u8>, Vec<u8>)>; 2]>,
    b1: Vec<Fq>,
    b2: Vec<Fq>,
    tx: SyncSender<(Vec<Fq>, Vec<Fq>)>,
    pub records: u64,
    pub pairs: u64,
    /// mates waiting for their partner: current bytes, and the largest count and bytes seen
    open_bytes: usize,
    pub peak_open: usize,
    pub peak_bytes: usize,
    /// whole reads of supplementary records, for mates whose primary record lies outside the regions
    extra: Option<Extra>,
    pub from_extra: u64,
}

/// An ALT-aware aligner (bwa mem with the .alt list) keeps the primary record of a read on the
/// primary assembly even when the read fits an ALT contig better; the ALT hit is written as a
/// supplementary record. A read from an intronic Alu or L1 copy of DRB3, DRB4 or another DRB1
/// haplotype than the one of the primary assembly has its primary record on some copy of that repeat
/// on another chromosome, so inside the regions only the supplementary record exists. Where such a
/// record is not hard-clipped it holds the whole read.
#[derive(Default)]
struct Extra {
    reads: AHashMap<Vec<u8>, [Option<(Vec<u8>, Vec<u8>)>; 2]>,
    /// hashes of the names whose two primary records were seen
    done: ahash::AHashSet<u64>,
}

fn name_hash(n: &[u8]) -> u64 {
    // FNV-1a
    n.iter().fold(0xcbf2_9ce4_8422_2325u64, |h, &b| (h ^ b as u64).wrapping_mul(0x0100_0000_01b3))
}

impl Pairer {
    /// `clipped`: the record has hard-clipped bases, so its sequence is not the whole read
    fn add(&mut self, name: &[u8], flags: Flags, clipped: bool, seq: Vec<u8>, qual: &[u8]) {
        self.records += 1;
        if flags.is_secondary() || !flags.is_segmented() {
            return;
        }
        let supp = flags.is_supplementary();
        if supp && (clipped || seq.is_empty() || self.extra.is_none()) {
            return;
        }
        let mate = if flags.is_first_segment() { 0 } else if flags.is_last_segment() { 1 } else { return };
        // a CRAM takes bases from its reference, which may be soft-masked (lower case)
        let mut seq = seq;
        seq.make_ascii_uppercase();
        // 0xFF marks a record without qualities
        let mut qual: Vec<u8> = if qual.len() == seq.len() && qual.first() != Some(&0xFF) { qual.to_vec() } else { vec![] };
        let seq = if flags.is_reverse_complemented() {
            qual.reverse();
            revcomp_into(&seq)
        } else {
            seq
        };
        if supp {
            let x = self.extra.as_mut().unwrap();
            let e = x.reads.entry(name.to_vec()).or_insert([None, None]);
            if e[mate].is_none() {
                e[mate] = Some((seq, qual));
            }
            return;
        }
        self.add_read(name, mate, seq, qual);
    }

    fn add_read(&mut self, name: &[u8], mate: usize, seq: Vec<u8>, qual: Vec<u8>) {
        let sz = name.len() + seq.len() + qual.len();
        let e = self.open.entry(name.to_vec()).or_insert([None, None]);
        e[mate] = Some((seq, qual));
        self.open_bytes += sz;
        if e[0].is_some() && e[1].is_some() {
            let [a, b] = self.open.remove(name).unwrap();
            let done = |x: &Option<(Vec<u8>, Vec<u8>)>| x.as_ref().map_or(0, |(s, q)| name.len() + s.len() + q.len());
            self.open_bytes -= done(&a) + done(&b);
            let nm = String::from_utf8_lossy(name).into_owned();
            let ((s1, q1), (s2, q2)) = (a.unwrap(), b.unwrap());
            self.b1.push(Fq { name: nm.clone(), seq: s1, qual: q1 });
            self.b2.push(Fq { name: nm, seq: s2, qual: q2 });
            self.pairs += 1;
            if let Some(x) = self.extra.as_mut() {
                x.done.insert(name_hash(name));
            }
            if self.b1.len() >= 50_000 {
                self.flush();
            }
        } else if self.open.len() > self.peak_open {
            self.peak_open = self.open.len();
        }
        self.peak_bytes = self.peak_bytes.max(self.open_bytes);
    }
    /// after the regions: complete the pairs that miss a primary record with the whole reads of the
    /// supplementary records, in the order of their names
    fn take_extra(&mut self) {
        let Some(x) = self.extra.take() else { return };
        let mut v: Vec<_> = x.reads.into_iter().filter(|(n, _)| !x.done.contains(&name_hash(n))).collect();
        v.sort_by(|a, b| a.0.cmp(&b.0));
        for (n, r) in v {
            let have = |k: usize| self.open.get(&n).map_or(false, |o| o[k].is_some());
            let (h0, h1) = (have(0), have(1));
            if !(h0 || r[0].is_some()) || !(h1 || r[1].is_some()) {
                continue;
            }
            for (k, (s, h)) in r.into_iter().zip([h0, h1]).enumerate() {
                if let (Some((s, q)), false) = (s, h) {
                    self.add_read(&n, k, s, q);
                }
            }
            self.from_extra += 1;
        }
    }

    fn flush(&mut self) {
        if !self.b1.is_empty() {
            let b1 = std::mem::take(&mut self.b1);
            let b2 = std::mem::take(&mut self.b2);
            self.tx.send((b1, b2)).unwrap();
        }
    }
}

/// stream all pairs of an indexed BAM or CRAM into `tx`; returns (records seen, pairs, singletons).
/// An I/O error (USB disk dropping out, volume briefly unmounted) does not abort the run: the
/// file is reopened after a pause and reading resumes after the last record already consumed.
/// Records arrive in the same order as in an uninterrupted pass, so results are unchanged.
pub fn stream(path: &str, reference: Option<&str>, threads: usize, tx: SyncSender<(Vec<Fq>, Vec<Fq>)>) -> (u64, u64, usize) {
    let mut p = Pairer { open: AHashMap::new(), b1: vec![], b2: vec![], tx, records: 0, pairs: 0, open_bytes: 0, peak_open: 0, peak_bytes: 0,
        extra: (std::env::var("HLA_SUPP").map_or(true, |v| v != "0")).then(Extra::default), from_extra: 0 };
    let tries = crate::util::io_retries();
    let mut attempt = 0;
    let mut last_eof: Option<u64> = None;
    loop {
        let skip = p.records;
        match pass(path, reference, threads, skip, &mut p) {
            Ok(()) => break,
            Err(e) => {
                // nothing read yet and the content is at fault (no index, not a BAM, cut short):
                // a pause does not help
                let eof = e.kind() == std::io::ErrorKind::UnexpectedEof;
                if crate::util::permanent(&e) || (eof && p.records == 0) {
                    crate::errors::fail("HW-E014", &format!("{path}: not a valid or complete BAM/CRAM with index ({e})"));
                }
                // the same early end at the same record after a reopen: the file itself is cut short
                if eof && last_eof == Some(p.records) {
                    crate::errors::fail("HW-E014", &format!("{path}: file ends early after {} records ({e}); it is truncated or damaged", p.records));
                }
                last_eof = if eof { Some(p.records) } else { None };
                attempt += 1;
                if attempt > tries {
                    crate::errors::fail("HW-E015", &format!("{path}: {e} (gave up after {tries} retries)"));
                }
                let wait = crate::util::backoff(attempt);
                eprintln!("[input] {path}: I/O error after {} records: {e}; retry {attempt}/{tries} in {wait}s", p.records);
                std::thread::sleep(std::time::Duration::from_secs(wait));
            }
        }
    }
    p.take_extra();
    p.flush();
    eprintln!("[input] {} pairs completed from supplementary records on ALT and HLA contigs", p.from_extra);
    eprintln!("[input] mates waiting for their partner: at most {} reads, {:.1} MB of names, bases and qualities", p.peak_open, p.peak_bytes as f64 / 1e6);
    (p.records, p.pairs, p.open.len())
}

fn err<E: std::fmt::Display>(e: E) -> std::io::Error {
    std::io::Error::other(e.to_string())
}

fn hard_buf(r: &noodles::sam::alignment::RecordBuf) -> bool {
    use noodles::sam::alignment::record::cigar::op::Kind;
    r.cigar().as_ref().iter().any(|o| o.kind() == Kind::HardClip)
}

fn hard_bam(r: &noodles::bam::Record) -> bool {
    use noodles::sam::alignment::record::cigar::op::Kind;
    r.cigar().iter().any(|o| o.map_or(true, |o| o.kind() == Kind::HardClip))
}

/// one record of a place: name, flags, hard-clipped, bases, qualities
type Rec = (Vec<u8>, Flags, bool, Vec<u8>, Vec<u8>);

/// The records of the places, in the order of the list. Each place is a jump in the file with little to
/// read there, so several readers share them; `open` gives a reader of its own to every thread.
fn read_places<Q, O>(places: &[String], threads: usize, open: O) -> std::io::Result<Vec<Rec>>
where
    Q: FnMut(&str) -> std::io::Result<Vec<Rec>>,
    O: Fn() -> std::io::Result<Q> + Sync,
{
    if places.is_empty() {
        return Ok(vec![]);
    }
    let next = std::sync::atomic::AtomicUsize::new(0);
    let parts: Vec<std::io::Result<Vec<(usize, Vec<Rec>)>>> = std::thread::scope(|sc| {
        let hs: Vec<_> = (0..threads.clamp(1, 16).min(places.len()))
            .map(|_| {
                sc.spawn(|| {
                    let mut q = open()?;
                    let mut out = vec![];
                    loop {
                        let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        let Some(reg) = places.get(i) else { return Ok(out) };
                        out.push((i, q(reg)?));
                    }
                })
            })
            .collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let mut all = vec![];
    for x in parts {
        all.extend(x?);
    }
    all.sort_by_key(|x| x.0);
    Ok(all.into_iter().flat_map(|x| x.1).collect())
}

/// one pass over regions and unmapped tail; records 1..=skip are read but not handed on
fn pass(path: &str, reference: Option<&str>, threads: usize, skip: u64, p: &mut Pairer) -> std::io::Result<()> {
    let mut seen: u64 = 0;
    let lower = path.to_ascii_lowercase();
    if lower.ends_with(".cram") {
        use noodles::{cram, fasta};
        // without a reference FASTA the reference windows built into the program decode the
        // CRAM (refpack.rs); HLA_BUILTIN_REF=0 restores the old behaviour (FASTA required)
        let builtin = reference.is_none() && std::env::var("HLA_BUILTIN_REF").map_or(true, |v| v != "0");
        let repo = match reference {
            Some(src) => fasta::Repository::new(fasta::repository::adapters::IndexedReader::new(
                fasta::io::indexed_reader::Builder::default().build_from_path(src).expect("reference fasta (.fai needed)"),
            )),
            None if builtin => {
                let h = cram::io::reader::Builder::default().build_from_path(path)?.read_header()?;
                crate::refpack::repository(&h).unwrap_or_else(|m| {
                    crate::errors::fail("HW-E017", &format!("{path}: {m}; give the reference FASTA the CRAM was made with"))
                })
            }
            None => Default::default(),
        };
        let mut rd = cram::io::reader::Builder::default().set_reference_sequence_repository(repo.clone()).build_from_path(path)?;
        let header = rd.read_header()?;
        let index = cram::fs::read_associated_index(path)?;
        let refs: Vec<(String, usize)> = header.reference_sequences().iter().map(|(n, m)| (n.to_string(), m.length().get())).collect();
        note_assembly(&refs);
        for reg in regions(&refs) {
            let region = reg.parse().unwrap();
            for r in rd.query(&header, &index, &region)?.records() {
                let r = r.map_err(|e| std::io::Error::new(e.kind(), format!("{reg}: {e}")))?;
                seen += 1;
                if seen <= skip {
                    continue;
                }
                let nm = r.name().map(|n| n.to_vec()).unwrap_or_default();
                if builtin && r.sequence().as_ref().contains(&0) {
                    // the record copies reference bases from outside the built-in windows
                    crate::errors::fail("HW-E017", &format!(
                        "{path}: read {} at {reg} needs reference bases that are not built into hla-wgs; give the reference FASTA the CRAM was made with",
                        String::from_utf8_lossy(&nm)
                    ));
                }
                p.add(&nm, r.flags(), hard_buf(&r), r.sequence().as_ref().to_vec(), r.quality_scores().as_ref());
            }
        }
        let far = read_places(&places(&refs), threads, || {
            let mut rd = cram::io::reader::Builder::default().set_reference_sequence_repository(repo.clone()).build_from_path(path)?;
            rd.read_header()?;
            let (header, index) = (&header, &index);
            Ok(move |reg: &str| {
                let region = reg.parse().unwrap();
                let mut v = vec![];
                for r in rd.query(header, index, &region)?.records() {
                    let r = r.map_err(|e| std::io::Error::new(e.kind(), format!("{reg}: {e}")))?;
                    // unknown reference bases at the edge of a place: such a read is none of ours
                    if builtin && r.sequence().as_ref().contains(&0) {
                        continue;
                    }
                    v.push((r.name().map(|n| n.to_vec()).unwrap_or_default(), r.flags(), hard_buf(&r), r.sequence().as_ref().to_vec(), r.quality_scores().as_ref().to_vec()));
                }
                Ok(v)
            })
        })?;
        for (nm, fl, hard, seq, qual) in far {
            seen += 1;
            if seen > skip {
                p.add(&nm, fl, hard, seq, &qual);
            }
        }
        p.take_extra();
        // a CRAM without unplaced unmapped reads (e.g. a region extract) has no such index entry;
        // noodles would then read past the end of the file
        let has_unmapped = index.iter().any(|e| e.reference_sequence_id().is_none());
        let unmapped: Box<dyn Iterator<Item = std::io::Result<noodles::sam::alignment::RecordBuf>>> =
            if has_unmapped { Box::new(rd.query_unmapped(&header, &index)?) } else { Box::new(std::iter::empty()) };
        for r in unmapped {
            let r = r?;
            seen += 1;
            if seen <= skip {
                continue;
            }
            let nm = r.name().map(|n| n.to_vec()).unwrap_or_default();
            p.add(&nm, r.flags(), hard_buf(&r), r.sequence().as_ref().to_vec(), r.quality_scores().as_ref());
        }
    } else {
        use noodles::{bam, bgzf};
        // multithreaded BGZF decompression over a large read buffer: the unmapped tail of a WGS
        // BAM is several GB, and USB disks like large sequential reads
        let workers = std::num::NonZero::new(threads.clamp(1, 8)).unwrap();
        let f = std::fs::File::open(path)?;
        let mut rd = bam::io::Reader::from(bgzf::io::MultithreadedReader::with_worker_count(
            workers,
            std::io::BufReader::with_capacity(8 << 20, f),
        ));
        let header = rd.read_header()?;
        let index = bam::fs::read_associated_index(path)
            .or_else(|_| {
                let alt = path.strip_suffix(".bam").map(|b| format!("{b}.bai")).unwrap_or_default();
                noodles::bam::bai::fs::read(&alt).map(noodles::bam::Index::Bai)
            })
            .map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, format!("index .bam.bai/.bai/.csi needed: {e}")))?;
        let refs: Vec<(String, usize)> = header.reference_sequences().iter().map(|(n, m)| (n.to_string(), m.length().get())).collect();
        note_assembly(&refs);
        for reg in regions(&refs) {
            let region = reg.parse().unwrap();
            for r in rd.query(&header, &index, &region)?.records() {
                let r = r?;
                seen += 1;
                if seen <= skip {
                    continue;
                }
                let nm = r.name().map(|n| n.to_vec()).unwrap_or_default();
                let seq: Vec<u8> = r.sequence().iter().collect();
                p.add(&nm, r.flags(), hard_bam(&r), seq, r.quality_scores().as_ref());
            }
        }
        let far = read_places(&places(&refs), threads, || {
            // jumps: a small buffer, no threads that read ahead
            let f = std::io::BufReader::with_capacity(1 << 16, std::fs::File::open(path)?);
            let mut rd = bam::io::Reader::new(f);
            rd.read_header()?;
            let (header, index) = (&header, &index);
            Ok(move |reg: &str| {
                let region = reg.parse().unwrap();
                let mut v = vec![];
                for r in rd.query(header, index, &region)?.records() {
                    let r = r?;
                    v.push((r.name().map(|n| n.to_vec()).unwrap_or_default(), r.flags(), hard_bam(&r), r.sequence().iter().collect(), r.quality_scores().as_ref().to_vec()));
                }
                Ok(v)
            })
        })?;
        for (nm, fl, hard, seq, qual) in far {
            seen += 1;
            if seen > skip {
                p.add(&nm, fl, hard, seq, &qual);
            }
        }
        p.take_extra();
        for r in rd.query_unmapped(&index)? {
            let r = r?;
            seen += 1;
            if seen <= skip {
                continue;
            }
            if crate::util::test_fault(seen) {
                return Err(err("injected test fault (HLA_TEST_IO_FAULT)"));
            }
            let nm = r.name().map(|n| n.to_vec()).unwrap_or_default();
            let seq: Vec<u8> = r.sequence().iter().collect();
            p.add(&nm, r.flags(), hard_bam(&r), seq, r.quality_scores().as_ref());
        }
    }
    Ok(())
}

#[cfg(test)]
mod place_tests {
    use super::{places, GRCH37_CHR6, GRCH38_CHR6};

    #[test]
    fn places_of_each_assembly() {
        let r = |v: &[(&str, usize)]| places(&v.iter().map(|(n, l)| (n.to_string(), *l)).collect::<Vec<_>>());
        // chromosome 1 of GRCh37 with both spellings, the decoy contig of hs37d5
        let a = r(&[("6", GRCH37_CHR6), ("1", 249_250_621), ("hs37d5", 35_477_943)]);
        let b = r(&[("chr6", GRCH37_CHR6), ("chr1", 249_250_621)]);
        assert!(a.iter().any(|x| x.starts_with("hs37d5:")));
        assert!(b.iter().any(|x| x.starts_with("chr1:")));
        assert_eq!(b, a.iter().filter(|x| !x.starts_with("hs")).map(|x| format!("chr{x}")).collect::<Vec<_>>());
        // chromosome 1 of GRCh38 takes the places of the other list
        let c = r(&[("chr6", GRCH38_CHR6), ("chr1", 248_956_422)]);
        assert!(c.iter().any(|x| x.starts_with("chr1:")) && c.iter().all(|x| !b.contains(x)));
        // unknown assembly, or ALT contigs in the header: none
        assert!(r(&[("chr6", 172_126_628), ("chr1", 248_387_328)]).is_empty());
        assert!(r(&[("chr6", GRCH38_CHR6), ("chr1", 248_956_422), ("chr6_GL000250v2_alt", 4_672_374)]).is_empty());
    }
}
