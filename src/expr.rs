//! Expression markers of HLA-C and HLA-DPB1, read off the called alleles.
//!
//! Three variants outside the coding sequence are known to change how much HLA-C or HLA-DP a
//! cell makes. Short-read variant callers often miss them (the 3′UTR site of HLA-C sits in a
//! C run whose context differs between allele lineages), but each of them goes with the allele:
//! - rs9277534 (HLA-DPB1 3′UTR, GRCh38 chr6:33087030 A>G): G marks high, A low HLA-DP
//!   expression (Petersdorf et al., N Engl J Med 2015;373:599-609). Read from the called allele's
//!   own genomic sequence in IPD-IMGT/HLA.
//! - rs67384697 (HLA-C 3′UTR, chr6:31268906-31268907 CC/C, "263ins/263del"): the deletion
//!   disrupts the miR-148a/b binding site and goes with higher HLA-C expression (Kulkarni et al.,
//!   Nature 2011;472:495-498). Read from the called allele's own genomic sequence.
//! - rs2395471 (HLA-C promoter, chr6:31272915 G>A): A binds Oct1 more strongly and marks higher
//!   HLA-C expression, G lower (Vince et al., Am J Hum Genet 2016;99:1353-1358; the paper notes
//!   that in C*03:04 and C*08:02 the change did not raise promoter activity). IPD-IMGT/HLA sequences do not reach it; the
//!   state per two-field allele comes from 338 assembled haplotypes (HPRC, HGSVC3), kept only where
//!   every haplotype of that allele agrees and there are at least two
//!   (`validation/results/expression/rs2395471_by_allele.tsv`).
//!
//! Positions and flanks are those of dbSNP and Ensembl (GRCh38, plus strand); both agree base for
//! base. The search aligns the 60 + allele + 60 bases of the reference to the sequence with free
//! ends (edit distance at most 15) and reads the bases at the variant.

/// how a marker's state is found for an allele
#[derive(Clone, Copy, PartialEq)]
pub enum Source {
    /// in the allele's own genomic sequence
    AlleleSequence,
    /// in the table from assembled haplotypes
    AssemblyTable,
}

pub struct Marker {
    pub rs: &'static str,
    pub gene: &'static str,
    pub grch38: &'static str,
    pub left: &'static str,
    pub ref_allele: &'static str,
    pub right: &'static str,
    /// gene on the minus strand of chr6 (its database sequences are reverse complements)
    pub minus: bool,
    /// (state on the plus strand, name, effect)
    pub states: &'static [(&'static str, &'static str, &'static str)],
    pub source: Source,
    pub reference: &'static str,
}

pub const MARKERS: &[Marker] = &[
    Marker {
        rs: "rs9277534",
        gene: "DPB1",
        grch38: "chr6:33087030",
        left: "TATTTCAGTGAGCTGCCCCCAAATCAAGTTTAGTGCCCTCATCCATTTATGTCTCAGACC",
        ref_allele: "A",
        right: "CTATTCTTAACTATTCAATGGTGAGCAGACTGCAAATCTGCCTGATAGGACCCATATTCC",
        minus: false,
        states: &[("A", "A", "low HLA-DP expression"), ("G", "G", "high HLA-DP expression")],
        source: Source::AlleleSequence,
        reference: "Petersdorf EW et al. High HLA-DP expression and graft-versus-host disease. N Engl J Med 2015;373:599-609. doi:10.1056/NEJMoa1500140",
    },
    Marker {
        rs: "rs67384697",
        gene: "C",
        grch38: "chr6:31268906-31268907",
        left: "ACAAATTTATATTCAGGTTCTTAACTTCATTAGGGAAGTAAGAAGTTGCAGCTCAGTGCA",
        ref_allele: "CC",
        right: "ATGAATTTGAGACAGAGATGGAGACATCCAGCCCCACCTCTCTGGAACAGGAAAGATGAT",
        minus: true,
        states: &[
            ("CC", "263ins", "miR-148a/b site intact, lower HLA-C expression"),
            ("C", "263del", "miR-148a/b site disrupted, higher HLA-C expression"),
        ],
        source: Source::AlleleSequence,
        reference: "Kulkarni S et al. Differential microRNA regulation of HLA-C expression and its association with HIV control. Nature 2011;472:495-498. doi:10.1038/nature09914",
    },
    Marker {
        rs: "rs2395471",
        gene: "C",
        grch38: "chr6:31272915",
        left: "AAAGCTCCTGTTTTACTTTCGCAGACTATGGTTCTGTGACTCTGGGTTGTTGCATTTAAA",
        ref_allele: "G",
        right: "TTATCCTCATTCTCTAGCCAGAGTTTCCCTGTGTGAGTCCAGAACATCTCCTGAATACAA",
        minus: true,
        states: RS2395471_STATES,
        source: Source::AssemblyTable,
        reference: RS2395471_REF,
    },
];

const RS2395471_STATES: &[(&str, &str, &str)] = &[
    ("A", "A", "stronger Oct1 binding in the promoter, higher HLA-C expression"),
    ("G", "G", "weaker Oct1 binding in the promoter, lower HLA-C expression"),
];
const RS2395471_REF: &str = "Vince N et al. HLA-C level is regulated by a polymorphic Oct1 binding site in the HLA-C promoter region. Am J Hum Genet 2016;99:1353-1358. doi:10.1016/j.ajhg.2016.09.023";

const TABLE: &str = include_str!("../validation/results/expression/rs2395471_by_allele.tsv");

pub fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&c| match c {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            x => x,
        })
        .collect()
}

/// Align `q` entirely to a part of `t` (free ends in `t`, unit costs). Returns the edit distance
/// and for each base of `q` the position in `t` it is aligned to (None inside an insertion), or
/// None if the best distance is above `max` or reached at two places farther apart than `q`.
pub fn locate(q: &[u8], t: &[u8], max: usize) -> Option<(usize, Vec<Option<usize>>)> {
    let (n, m) = (q.len(), t.len());
    if m == 0 {
        return None;
    }
    let w = m + 1;
    // d[i*w + j]: distance of q[..i] ending at t[..j]
    let mut d = vec![0u16; (n + 1) * w];
    for i in 1..=n {
        d[i * w] = i as u16;
        for j in 1..=m {
            let sub = d[(i - 1) * w + j - 1] + (q[i - 1] != t[j - 1]) as u16;
            let del = d[(i - 1) * w + j] + 1;
            let ins = d[i * w + j - 1] + 1;
            d[i * w + j] = sub.min(del).min(ins);
        }
    }
    let last = &d[n * w..];
    let best = *last.iter().min()? as usize;
    if best > max {
        return None;
    }
    let ends: Vec<usize> = (0..=m).filter(|&j| last[j] as usize == best).collect();
    if ends.last()? - ends[0] > n {
        return None;
    }
    let (mut i, mut j) = (n, ends[0]);
    let mut map = vec![None; n];
    while i > 0 {
        let here = d[i * w + j];
        if j > 0 && here == d[(i - 1) * w + j - 1] + (q[i - 1] != t[j - 1]) as u16 {
            map[i - 1] = Some(j - 1);
            i -= 1;
            j -= 1;
        } else if here == d[(i - 1) * w + j] + 1 {
            i -= 1;
        } else {
            j -= 1;
        }
    }
    Some((best, map))
}

/// state of the marker in a sequence given in plus-strand orientation, with the edit distance
pub fn state_plus(m: &Marker, t: &[u8]) -> Option<(String, usize)> {
    let q: Vec<u8> = [m.left, m.ref_allele, m.right].concat().into_bytes();
    let (ed, map) = locate(&q, t, 15)?;
    let l = m.left.len();
    if m.ref_allele.len() == 1 {
        let p = map[l]?;
        // the bases next to the variant must be aligned next to it
        if map[l - 1]? + 1 != p || map[l + 1]? != p + 1 {
            return None;
        }
        Some(((t[p] as char).to_string(), ed))
    } else {
        // homopolymer indel: length of the run of the repeated base after the anchor base
        let base = m.ref_allele.as_bytes()[0];
        let a = map[l - 1]?;
        let k = t[a + 1..].iter().take_while(|&&c| c == base).count();
        Some((String::from_utf8(vec![base; k]).unwrap(), ed))
    }
}

/// state in a database allele sequence (gene orientation)
pub fn state_in_allele(m: &Marker, genomic: &[u8]) -> Option<String> {
    let t = if m.minus { revcomp(genomic) } else { genomic.to_vec() };
    state_plus(m, &t).map(|x| x.0)
}

/// the sequence of an allele that is its own: none for imputed alleles, the part before flank
/// extension for extended ones
pub fn own_sequence(a: &crate::db::Allele) -> Option<&[u8]> {
    if a.imputed || a.genomic.is_empty() {
        None
    } else if a.extended {
        a.orig.as_deref()
    } else {
        Some(&a.genomic)
    }
}

fn two_field(name: &str) -> String {
    name.split(':').take(2).collect::<Vec<_>>().join(":")
}

/// state of marker `m` for the allele `name` of gene `m.gene`, and where it comes from: the
/// allele's own sequence (none for alleles without one), or for table markers the assembly table
/// at two fields
pub fn state_for(m: &Marker, name: &str, alleles: &[crate::db::Allele]) -> Option<(String, &'static str)> {
    match m.source {
        Source::AssemblyTable => {
            let k = two_field(name);
            TABLE.lines().filter(|l| !l.starts_with('#')).find_map(|l| {
                let r: Vec<&str> = l.split('\t').collect();
                (r.len() >= 4 && r[0] == m.rs && r[1] == k).then(|| (r[2].to_string(), "assembled haplotypes of the same two-field allele"))
            })
        }
        Source::AlleleSequence => {
            // only the allele's own sequence: a state taken from other alleles of the same three
            // fields was wrong in 1 of 9 checked haplotypes (C*15:02:01:13, HG00738)
            alleles.iter().find(|a| a.name == name).and_then(own_sequence).and_then(|s| state_in_allele(m, s)).map(|s| (s, "allele sequence"))
        }
    }
}

/// JSON of the markers of gene `g` for allele `name` (empty if the gene has none)
pub fn json(g: &str, name: &str, alleles: &[crate::db::Allele]) -> Vec<serde_json::Value> {
    MARKERS
        .iter()
        .filter(|m| m.gene == g)
        .map(|m| {
            let st = state_for(m, name, alleles);
            let named = st.as_ref().and_then(|(s, _)| m.states.iter().find(|x| x.0 == s));
            serde_json::json!({
                "rs": m.rs, "grch38": m.grch38,
                "state": st.as_ref().map(|x| x.0.clone()),
                "name": named.map(|x| x.1),
                "effect": named.map(|x| x.2),
                "from": st.as_ref().map(|x| x.1),
                "reference": m.reference,
            })
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn locate_snv_and_indel() {
        let m = &MARKERS[0];
        let mut t = b"GGGGGGGGGG".to_vec();
        t.extend_from_slice(m.left.as_bytes());
        t.push(b'G');
        t.extend_from_slice(m.right.as_bytes());
        t.extend_from_slice(b"TTTTTTT");
        assert_eq!(state_plus(m, &t).unwrap(), ("G".to_string(), 1));
        let m = &MARKERS[1];
        let mut t = m.left.as_bytes().to_vec();
        t.push(b'C');
        t.extend_from_slice(m.right.as_bytes());
        assert_eq!(state_plus(m, &t).unwrap().0, "C");
        // gene orientation of a minus-strand gene
        let mut p = m.left.as_bytes().to_vec();
        p.extend_from_slice(b"CC");
        p.extend_from_slice(m.right.as_bytes());
        assert_eq!(state_in_allele(m, &revcomp(&p)).unwrap(), "CC");
        assert!(state_plus(m, b"ACGTACGTACGT").is_none());
    }
}
