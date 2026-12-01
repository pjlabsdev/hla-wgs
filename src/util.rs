use flate2::read::MultiGzDecoder;
use std::io::{BufRead, BufReader};

pub fn open_reader(p: &str) -> Box<dyn BufRead> {
    let f = crate::vfs::open(p).unwrap_or_else(|e| panic!("{p}: {e}"));
    if p.ends_with(".gz") {
        Box::new(BufReader::with_capacity(1 << 20, MultiGzDecoder::new(f)))
    } else {
        Box::new(BufReader::with_capacity(1 << 20, f))
    }
}

/// pause before a retry after an I/O error; the browser build has no sleep (and its files are
/// local, so a retry would not help there anyway)
pub fn pause(secs: u64) {
    #[cfg(not(target_arch = "wasm32"))]
    std::thread::sleep(std::time::Duration::from_secs(secs));
    #[cfg(target_arch = "wasm32")]
    let _ = secs;
}

/// errors that a pause cannot cure: the content itself is wrong
pub fn permanent(e: &std::io::Error) -> bool {
    matches!(e.kind(), std::io::ErrorKind::InvalidData | std::io::ErrorKind::InvalidInput)
}

fn bad(msg: String) -> std::io::Error {
    std::io::Error::new(std::io::ErrorKind::InvalidData, msg)
}

pub struct Fq {
    pub name: String,
    pub seq: Vec<u8>,
    /// base qualities (Phred, not offset); empty when the input has none
    pub qual: Vec<u8>,
}

/// how often an I/O error on the input is retried (env HLA_IO_RETRIES, default 6)
pub fn io_retries() -> u32 {
    if cfg!(target_arch = "wasm32") {
        return 0;
    }
    std::env::var("HLA_IO_RETRIES").ok().and_then(|v| v.parse().ok()).unwrap_or(6)
}

/// Test hook: env HLA_TEST_IO_FAULT=N makes the first read pass fail once after N records
/// (BAM/CRAM) or pairs (FASTQ), so that the retry path can be checked without pulling a disk.
pub fn test_fault(n: u64) -> bool {
    use std::sync::atomic::{AtomicBool, Ordering};
    static FIRED: AtomicBool = AtomicBool::new(false);
    match std::env::var("HLA_TEST_IO_FAULT").ok().and_then(|v| v.parse::<u64>().ok()) {
        Some(at) if n >= at && !FIRED.swap(true, Ordering::SeqCst) => true,
        _ => false,
    }
}

/// pause before retry k (1-based): 5, 10, 20, 40, 80, 160 s, at most 300 s
pub fn backoff(k: u32) -> u64 {
    if std::env::var("HLA_TEST_IO_FAULT").is_ok() {
        return 1;
    }
    (5u64 << (k.saturating_sub(1)).min(6)).min(300)
}

/// next n FASTQ records (name = header up to first space, /1 /2 stripped); I/O errors are returned
pub fn read_fq_res(r: &mut dyn BufRead, n: usize) -> std::io::Result<Vec<Fq>> {
    let mut out = Vec::with_capacity(n);
    let mut l = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
    for _ in 0..n {
        for (i, x) in l.iter_mut().enumerate() {
            x.clear();
            if r.read_until(b'\n', x)? == 0 {
                if i == 0 {
                    return Ok(out);
                }
                return Err(bad(format!("FASTQ ends in the middle of a record (record {}); the file is truncated", out.len() + 1)));
            }
            while x.last().map_or(false, |c| *c == b'\n' || *c == b'\r') {
                x.pop();
            }
            if i == 0 && x.first() != Some(&b'@') {
                return Err(bad(format!("not a FASTQ file: record {} does not start with '@'", out.len() + 1)));
            }
        }
        if l[2].first() != Some(&b'+') {
            return Err(bad(format!("not a FASTQ record (record {}): the third line must start with '+'", out.len() + 1)));
        }
        let h = &l[0][1..];
        let e = h.iter().position(|&c| c == b' ' || c == b'\t').unwrap_or(h.len());
        let mut nm = &h[..e];
        if nm.len() > 2 && nm[nm.len() - 2] == b'/' {
            nm = &nm[..nm.len() - 2];
        }
        // qualities as Phred values; a missing or malformed quality line counts as no qualities
        let qual: Vec<u8> = if l[3].len() == l[1].len() { l[3].iter().map(|&c| c.saturating_sub(33)).collect() } else { vec![] };
        out.push(Fq { name: String::from_utf8_lossy(nm).into_owned(), seq: std::mem::take(&mut l[1]), qual });
    }
    Ok(out)
}

/// open_reader that reports a missing or unreadable file instead of aborting
pub fn try_open_reader(p: &str) -> std::io::Result<Box<dyn BufRead + Send>> {
    let f = crate::vfs::open(p)?;
    Ok(if p.ends_with(".gz") {
        Box::new(BufReader::with_capacity(1 << 20, MultiGzDecoder::new(f)))
    } else {
        Box::new(BufReader::with_capacity(1 << 20, f))
    })
}

/// A gzip file decoded on its own thread: the decoder fills 4 MB blocks ahead (up to 4 in flight)
/// while the caller parses the previous ones. On a whole-genome FASTQ at 10 threads the read
/// stage was bound by one thread doing gzip decoding and parsing of both files (HG001 30x on the
/// M5: 632 s at 10 threads against 599 s at 4). HLA_FQ_SERIAL=1 decodes in the parsing thread.
struct AheadReader {
    rx: std::sync::mpsc::Receiver<std::io::Result<Vec<u8>>>,
    buf: Vec<u8>,
    pos: usize,
    done: bool,
}

impl std::io::Read for AheadReader {
    fn read(&mut self, out: &mut [u8]) -> std::io::Result<usize> {
        let b = self.fill_buf()?;
        let n = b.len().min(out.len());
        out[..n].copy_from_slice(&b[..n]);
        self.consume(n);
        Ok(n)
    }
}

impl BufRead for AheadReader {
    fn fill_buf(&mut self) -> std::io::Result<&[u8]> {
        while self.pos >= self.buf.len() && !self.done {
            match self.rx.recv() {
                Ok(Ok(b)) => {
                    self.buf = b;
                    self.pos = 0;
                }
                Ok(Err(e)) => return Err(e),
                Err(_) => self.done = true,
            }
        }
        Ok(&self.buf[self.pos.min(self.buf.len())..])
    }
    fn consume(&mut self, n: usize) {
        self.pos += n;
    }
}

/// R1 and R2 read one after the other in the calling thread: HLA_FQ_SERIAL=1, and always in the
/// browser build (one thread)
fn fq_serial() -> bool {
    cfg!(target_arch = "wasm32") || std::env::var("HLA_FQ_SERIAL").is_ok_and(|v| v == "1")
}

fn open_fq_reader(p: &str) -> std::io::Result<Box<dyn BufRead + Send>> {
    if !p.ends_with(".gz") || fq_serial() {
        return try_open_reader(p);
    }
    // off by default: on HG001 30x (Apple M5, 10 threads) the wall time was the same within the
    // measurement and the CPU time 4 % higher (validation/results/fastq_bgzf)
    open_gz_reader(p, std::env::var("HLA_FQ_BGZF").is_ok_and(|v| v == "1"))
}

/// gzip FASTQ on a decoder thread; `bgzf`: inflate BGZF blocks in parallel
fn open_gz_reader(p: &str, bgzf: bool) -> std::io::Result<Box<dyn BufRead + Send>> {
    let f = std::fs::File::open(p)?;
    let (tx, rx) = std::sync::mpsc::sync_channel::<std::io::Result<Vec<u8>>>(4);
    std::thread::spawn(move || {
        if bgzf {
            bgzf_parallel(f, &tx);
        } else {
            gz_serial(f, &tx);
        }
    });
    Ok(Box::new(AheadReader { rx, buf: vec![], pos: 0, done: false }))
}

/// one gzip decoder on this thread, 4 MB blocks into the channel
fn gz_serial(rd: impl std::io::Read, tx: &std::sync::mpsc::SyncSender<std::io::Result<Vec<u8>>>) {
    use std::io::Read;
    let mut d = MultiGzDecoder::new(BufReader::with_capacity(1 << 20, rd));
    loop {
        let mut b = vec![0u8; 4 << 20];
        let mut n = 0;
        let r = loop {
            match d.read(&mut b[n..]) {
                Ok(0) => break Ok(()),
                Ok(k) => {
                    n += k;
                    if n == b.len() {
                        break Ok(());
                    }
                }
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                Err(e) => break Err(e),
            }
        };
        b.truncate(n);
        let last = n == 0;
        if n > 0 && tx.send(Ok(b)).is_err() {
            return;
        }
        if let Err(e) = r {
            let _ = tx.send(Err(e));
            return;
        }
        if last {
            return;
        }
    }
}

/// Length of the BGZF member that starts at `h` (header, deflate data, CRC32, size), and the
/// offset of its deflate data; None if `h` does not start with a complete BGZF header: gzip
/// magic, deflate, FEXTRA with a "BC" subfield, no file name, comment or header CRC.
fn bgzf_member(h: &[u8]) -> Option<(usize, usize)> {
    if h.len() < 12 || h[0] != 0x1f || h[1] != 0x8b || h[2] != 8 || h[3] & 4 == 0 || h[3] & (2 | 8 | 16) != 0 {
        return None;
    }
    let xlen = u16::from_le_bytes([h[10], h[11]]) as usize;
    let ex = h.get(12..12 + xlen)?;
    let mut i = 0;
    while i + 4 <= ex.len() {
        let sl = u16::from_le_bytes([ex[i + 2], ex[i + 3]]) as usize;
        if ex[i] == b'B' && ex[i + 1] == b'C' && sl == 2 && i + 6 <= ex.len() {
            let len = u16::from_le_bytes([ex[i + 4], ex[i + 5]]) as usize + 1;
            return (len >= 12 + xlen + 8).then_some((len, 12 + xlen));
        }
        i += 4 + sl;
    }
    None
}

/// inflate one complete BGZF member and check its CRC32 and length
fn bgzf_inflate(m: &[u8], data: usize) -> std::io::Result<Vec<u8>> {
    let n = m.len();
    let crc = u32::from_le_bytes(m[n - 8..n - 4].try_into().unwrap());
    let isize = u32::from_le_bytes(m[n - 4..].try_into().unwrap()) as usize;
    let mut out = Vec::with_capacity(isize);
    let mut d = flate2::Decompress::new(false);
    let st = d
        .decompress_vec(&m[data..n - 8], &mut out, flate2::FlushDecompress::Finish)
        .map_err(|e| bad(format!("BGZF block: {e}")))?;
    let mut c = flate2::Crc::new();
    c.update(&out);
    if st != flate2::Status::StreamEnd || out.len() != isize || c.sum() != crc {
        return Err(bad("BGZF block: corrupt deflate data (CRC or length mismatch)".into()));
    }
    Ok(out)
}

/// BGZF (blocked gzip, as written by bgzip and by most sequencer software): every member
/// carries its compressed size, so a batch of members is inflated on all cores and handed on in
/// file order, with CRC32 and length checked per member like the serial decoder does. The
/// output is the same byte stream as MultiGzDecoder's. At the first member that is not BGZF the
/// rest of the file (from that member on) goes through the serial decoder, so plain gzip and
/// mixed files read as before. Used only with HLA_FQ_BGZF=1; the default is the single decoder
/// thread per file.
fn bgzf_parallel(mut f: std::fs::File, tx: &std::sync::mpsc::SyncSender<std::io::Result<Vec<u8>>>) {
    use rayon::prelude::*;
    use std::io::Read;
    let mut pend: Vec<u8> = Vec::new();
    let mut eof = false;
    // a member was inflated here
    let mut any = false;
    loop {
        // members of up to about 4 MB output, all complete in `pend`
        let mut ms: Vec<(usize, usize, usize)> = vec![];
        let mut pos = 0;
        let mut out = 0usize;
        let mut plain = false;
        loop {
            match bgzf_member(&pend[pos..]) {
                Some((len, data)) if pos + len <= pend.len() => {
                    let isize = u32::from_le_bytes(pend[pos + len - 4..pos + len].try_into().unwrap()) as usize;
                    // a BGZF block holds at most 64 KiB; a larger member is left to the serial decoder
                    if isize > 1 << 16 {
                        plain = true;
                        break;
                    }
                    out += isize;
                    ms.push((pos, len, data));
                    pos += len;
                    if out >= 4 << 20 {
                        break;
                    }
                }
                Some(_) => break,
                None if pend.len() - pos >= 12 + 65536 || (eof && pos < pend.len()) => {
                    plain = true;
                    break;
                }
                None => break,
            }
        }
        if !ms.is_empty() {
            let parts: Vec<std::io::Result<Vec<u8>>> =
                ms.par_iter().map(|&(p, l, d)| bgzf_inflate(&pend[p..p + l], d)).collect();
            let mut b = Vec::with_capacity(out);
            for r in parts {
                match r {
                    Ok(x) => b.extend_from_slice(&x),
                    Err(e) => {
                        if !b.is_empty() {
                            let _ = tx.send(Ok(b));
                        }
                        let _ = tx.send(Err(e));
                        return;
                    }
                }
            }
            if !b.is_empty() && tx.send(Ok(b)).is_err() {
                return;
            }
            pend.drain(..pos);
            any = true;
            continue;
        }
        if plain {
            gz_serial(std::io::Cursor::new(pend).chain(f), tx);
            return;
        }
        if eof {
            if !pend.is_empty() || !any {
                // a truncated last member, or an empty file: the serial decoder answers as before
                gz_serial(std::io::Cursor::new(pend).chain(f), tx);
            }
            return;
        }
        let have = pend.len();
        pend.resize(have + (4 << 20), 0);
        let mut n = have;
        while n < pend.len() {
            match f.read(&mut pend[n..]) {
                Ok(0) => {
                    eof = true;
                    break;
                }
                Ok(k) => n += k,
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                Err(e) => {
                    let _ = tx.send(Err(e));
                    return;
                }
            }
        }
        pend.truncate(n);
    }
}

/// Paired FASTQ reader that survives I/O errors: after a pause both files are reopened and the
/// records already delivered are skipped, so the caller sees the same sequence of batches as
/// in an uninterrupted read.
pub struct PairedFq {
    paths: [String; 2],
    rd: Option<[Box<dyn BufRead + Send>; 2]>,
    /// R1 and R2 parsed ahead on their own threads (one batch each in flight)
    ch: Option<[std::sync::mpsc::Receiver<std::io::Result<Vec<Fq>>>; 2]>,
    done: u64,
}

/// open one FASTQ, skip the records delivered before an I/O error, then parse batches of n on
/// this thread until the end of the file or an error
fn parse_ahead(path: String, skip: u64, n: usize) -> std::sync::mpsc::Receiver<std::io::Result<Vec<Fq>>> {
    let (tx, rx) = std::sync::mpsc::sync_channel(1);
    std::thread::spawn(move || {
        let mut r = match open_fq_reader(&path) {
            Ok(r) => r,
            Err(e) => {
                let _ = tx.send(Err(e));
                return;
            }
        };
        let mut left = skip;
        while left > 0 {
            let k = left.min(50_000) as usize;
            match read_fq_res(&mut *r, k) {
                Ok(x) if x.len() == k => left -= k as u64,
                Ok(_) => {
                    let _ = tx.send(Err(std::io::Error::other("input shorter than before the I/O error")));
                    return;
                }
                Err(e) => {
                    let _ = tx.send(Err(e));
                    return;
                }
            }
        }
        loop {
            let b = read_fq_res(&mut *r, n);
            let stop = b.as_ref().map_or(true, |v| v.is_empty());
            if tx.send(b).is_err() || stop {
                return;
            }
        }
    });
    rx
}

impl PairedFq {
    pub fn new(r1: &str, r2: &str) -> Self {
        PairedFq { paths: [r1.to_string(), r2.to_string()], rd: None, ch: None, done: 0 }
    }

    fn try_batch(&mut self, n: usize) -> std::io::Result<(Vec<Fq>, Vec<Fq>)> {
        // R1 and R2 are decoded and parsed at the same time, each on its own threads: on a
        // whole-genome FASTQ at 10 threads the reading was the slowest step of the run.
        // HLA_FQ_SERIAL=1 reads them one after the other in this thread as before (same batches).
        let (b1, b2) = if fq_serial() {
            if self.rd.is_none() {
                let mut a = open_fq_reader(&self.paths[0])?;
                let mut b = open_fq_reader(&self.paths[1])?;
                let mut left = self.done;
                while left > 0 {
                    let k = left.min(50_000) as usize;
                    let (x, y) = (read_fq_res(&mut *a, k)?, read_fq_res(&mut *b, k)?);
                    if x.len() != k || y.len() != k {
                        return Err(std::io::Error::other("input shorter than before the I/O error"));
                    }
                    left -= k as u64;
                }
                self.rd = Some([a, b]);
            }
            let [a, b] = self.rd.as_mut().unwrap();
            (read_fq_res(&mut **a, n)?, read_fq_res(&mut **b, n)?)
        } else {
            if self.ch.is_none() {
                self.ch = Some([parse_ahead(self.paths[0].clone(), self.done, n), parse_ahead(self.paths[1].clone(), self.done, n)]);
            }
            let [a, b] = self.ch.as_ref().unwrap();
            let get = |r: &std::sync::mpsc::Receiver<std::io::Result<Vec<Fq>>>| r.recv().unwrap_or_else(|_| Ok(vec![]));
            let (x, y) = (get(a), get(b));
            (x?, y?)
        };
        if b1.len() != b2.len() {
            return Err(bad(format!("R1 and R2 hold different numbers of reads (after {} pairs)", self.done + b1.len().min(b2.len()) as u64)));
        }
        self.done += b1.len() as u64;
        if test_fault(self.done) {
            self.done -= b1.len() as u64;
            return Err(std::io::Error::other("injected test fault (HLA_TEST_IO_FAULT)"));
        }
        Ok((b1, b2))
    }

    /// next batch of up to n pairs; empty at the end of the input
    pub fn batch(&mut self, n: usize) -> (Vec<Fq>, Vec<Fq>) {
        let tries = io_retries();
        let mut attempt = 0;
        loop {
            match self.try_batch(n) {
                Ok(x) => return x,
                Err(e) => {
                    if permanent(&e) || e.kind() == std::io::ErrorKind::UnexpectedEof {
                        crate::errors::fail("HW-E016", &format!("{} / {}: {e}", self.paths[0], self.paths[1]));
                    }
                    self.rd = None;
                    self.ch = None;
                    attempt += 1;
                    if attempt > tries {
                        crate::errors::fail("HW-E015", &format!("{}: {e} (gave up after {tries} retries)", self.paths[0]));
                    }
                    let wait = backoff(attempt);
                    eprintln!("[input] {}: I/O error after {} pairs: {e}; retry {attempt}/{tries} in {wait}s", self.paths[0], self.done);
                    pause(wait);
                }
            }
        }
    }
}

pub fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&c| match c {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            b'a' => b't',
            b'c' => b'g',
            b'g' => b'c',
            b't' => b'a',
            x => x,
        })
        .collect()
}

#[cfg(test)]
mod bgzf_tests {
    use std::io::{Read, Write};

    fn block(data: &[u8]) -> Vec<u8> {
        let mut e = flate2::write::DeflateEncoder::new(vec![], flate2::Compression::new(6));
        e.write_all(data).unwrap();
        let comp = e.finish().unwrap();
        let bsize = 18 + comp.len() + 8;
        let mut b = vec![0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0];
        b.extend_from_slice(&((bsize - 1) as u16).to_le_bytes());
        b.extend_from_slice(&comp);
        let mut c = flate2::Crc::new();
        c.update(data);
        b.extend_from_slice(&c.sum().to_le_bytes());
        b.extend_from_slice(&(data.len() as u32).to_le_bytes());
        b
    }

    fn text(n: usize) -> Vec<u8> {
        let mut s = vec![];
        for i in 0..n {
            s.extend_from_slice(format!("@r{i}\nACGTTGCA{}\n+\nIIIIIIII{}\n", i % 97, i % 89).as_bytes());
        }
        s
    }

    fn read_all(p: &std::path::Path) -> std::io::Result<Vec<u8>> {
        let mut r = super::open_gz_reader(p.to_str().unwrap(), true)?;
        let mut v = vec![];
        r.read_to_end(&mut v)?;
        Ok(v)
    }

    fn tmp(name: &str, bytes: &[u8]) -> std::path::PathBuf {
        let p = std::env::temp_dir().join(format!("hla-wgs-bgzf-{}-{name}.fq.gz", std::process::id()));
        std::fs::write(&p, bytes).unwrap();
        p
    }

    #[test]
    fn bgzf_same_bytes_as_text() {
        let t = text(200_000);
        let mut f = vec![];
        for c in t.chunks(65280) {
            f.extend(block(c));
        }
        f.extend(block(b""));
        let p = tmp("ok", &f);
        assert_eq!(read_all(&p).unwrap(), t);
        let _ = std::fs::remove_file(p);
    }

    #[test]
    fn bgzf_then_plain_gzip_member() {
        let t = text(50_000);
        let (a, b) = t.split_at(t.len() / 3);
        let mut f = vec![];
        for c in a.chunks(65280) {
            f.extend(block(c));
        }
        let mut g = flate2::write::GzEncoder::new(vec![], flate2::Compression::fast());
        g.write_all(b).unwrap();
        f.extend(g.finish().unwrap());
        let p = tmp("mixed", &f);
        assert_eq!(read_all(&p).unwrap(), t);
        let _ = std::fs::remove_file(p);
    }

    /// what the single decoder gives for the same bytes
    fn serial(bytes: &[u8]) -> std::io::Result<Vec<u8>> {
        let mut v = vec![];
        flate2::read::MultiGzDecoder::new(bytes).read_to_end(&mut v)?;
        Ok(v)
    }

    #[test]
    fn odd_files_as_the_single_decoder() {
        let t = text(30_000);
        let mut ok = vec![];
        for c in t.chunks(65280) {
            ok.extend(block(c));
        }
        // empty file, no end-of-file block, bytes after the last block, a member that claims BGZF
        // but holds more than 64 KiB
        let mut junk = ok.clone();
        junk.extend_from_slice(&[0u8; 40]);
        let big = {
            let mut e = flate2::write::DeflateEncoder::new(vec![], flate2::Compression::new(9));
            let data = vec![b'A'; 300_000];
            e.write_all(&data).unwrap();
            let comp = e.finish().unwrap();
            let mut b = vec![0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0];
            b.extend_from_slice(&((18 + comp.len() + 8 - 1) as u16).to_le_bytes());
            b.extend_from_slice(&comp);
            let mut c = flate2::Crc::new();
            c.update(&data);
            b.extend_from_slice(&c.sum().to_le_bytes());
            b.extend_from_slice(&(data.len() as u32).to_le_bytes());
            let mut f = ok.clone();
            f.extend(b);
            f
        };
        for (name, f) in [("empty", vec![]), ("noeof", ok.clone()), ("junk", junk), ("big", big)] {
            let p = tmp(name, &f);
            let (a, b) = (read_all(&p), serial(&f));
            assert_eq!(a.is_ok(), b.is_ok(), "{name}: {a:?} against {b:?}");
            if let (Ok(a), Ok(b)) = (a, b) {
                assert_eq!(a, b, "{name}");
            }
            let _ = std::fs::remove_file(p);
        }
    }

    #[test]
    fn bgzf_bad_crc_is_an_error() {
        let t = text(20_000);
        let mut f = vec![];
        for c in t.chunks(65280) {
            f.extend(block(c));
        }
        let n = f.len();
        f[n - 6] ^= 1; // CRC of the last block
        let p = tmp("crc", &f);
        let e = read_all(&p).unwrap_err();
        assert_eq!(e.kind(), std::io::ErrorKind::InvalidData);
        let _ = std::fs::remove_file(p);
    }

    #[test]
    fn bgzf_truncated_is_an_error() {
        let t = text(20_000);
        let mut f = vec![];
        for c in t.chunks(65280) {
            f.extend(block(c));
        }
        f.truncate(f.len() - 100);
        let p = tmp("trunc", &f);
        assert!(read_all(&p).is_err());
        let _ = std::fs::remove_file(p);
    }
}
