# KIR ligand and HLA-B leader rules

```
hla-wgs-validate ligand-rules DBDIR PROTDIR validation/results/ligand_rules
```

`DBDIR`: the database of IPD-IMGT/HLA 3.66 (`hladb.json.gz`, `rel_dna_ser.txt`). `PROTDIR`: the
protein files of the same release (`fasta/A_prot.fasta`, `B_prot.fasta`, `C_prot.fasta` of
github.com/ANHIG/IMGTHLA), used only here and not stored. hla-wgs reads the ligand group and the
HLA-B leader residue -21 from the coding sequence of the called allele (`src/groups.rs`):
residue 80 of HLA-C (N: C1, K: C2), residues 82 and 83 of HLA-A and -B (L and R with I or T at
residue 80: Bw4; G at 83 in HLA-B: Bw6), and the fourth residue of the HLA-B leader (M or T).

## 1. Against the published translation (`protein.tsv`)

| Rule | Alleles compared | Same | Different |
|---|---|---|---|
| HLA-A ligand | 6663 | 6661 | 2 |
| HLA-B ligand | 7986 | 7983 | 3 |
| HLA-B leader -21 | 7986 | 7983 | 3 |
| HLA-C ligand | 7169 | 7161 | 8 |

All 16 differences are alleles with the suffix Q (expression questionable), whose published
protein differs from the plain translation of the coding sequence; hla-wgs calls them by name like
any other allele.

## 2. Against the serology (`serology.tsv`)

The antigen of each allele from the WMDA table `rel_dna_ser.txt` (unambiguous antigen), grouped by
the list of Bw4- and Bw6-associated antigens of hla.alleles.org ("Bw4 and Bw6 associated
specificities", Anthony Nolan Research Institute, updated 14 Oct 2026; a split antigen named in the
list wins over its broad antigen, e.g. B2708 is Bw6):

| Gene | Serology | Sequence | Alleles |
|---|---|---|---|
| A | Bw4 (A23, A24, A2403, A25, A32) | Bw4 | 540 |
| A | other antigens | none | 2270 |
| A | other antigens | Bw4 | 1 (A\*68:36) |
| B | Bw4 | Bw4 | 1327 |
| B | Bw4 | Bw6 | 5 (B\*27:12:01:01-03, B\*37:05, B\*47:02) |
| B | Bw6 | Bw6 | 1599 |
| B | Bw6 | Bw4 | 3 (B\*18:09, B\*40:13, B\*56:07) |

5736 of 5745 alleles agree (99.8 %). The 9 others carry the other motif at residues 77 to 83 in
the published protein as well (section 1): their serological antigen follows the rest of the
molecule, the KIR3DL1 ligand follows these residues (Gumperz et al., J Immunol 1997;158:5237-5241),
so hla-wgs reports the motif.

## 3. HLA-B leader -21 per allele group (`leader_groups.tsv`)

Horowitz et al. (Sci Immunol 2016;1:eaag1672) state that nine Bw6 allotype groups and one Bw4 group
(HLA-B\*38:01) carry -21M and name B\*07, B\*08, B\*73:01 and B\*81:01. Majority per first field from
the rule: -21M in exactly ten groups, B\*07, 08, 14, 38, 39, 42, 48, 67, 73 and 81; nine of them
Bw6, B\*38 Bw4. Inside these groups 5 of 1802 alleles have -21T, in all other groups 16 rare
alleles -21M; hla-wgs reports the residue of the called allele itself.

## 4. Against the curated ligand fields of IPD-IMGT/HLA

Checked once on 2026-11-30 outside this command: the fields `matching.kir_ligand` and
`matching.b_leader` of the IPD-IMGT/HLA API (the data behind the IPD-KIR ligand calculator) against
the same residues. C1/C2: 6887 of 6887 comparable HLA-C alleles the same, including the exceptions
inside allele groups (C\*16:02 is C2). Leader -21: 7700 of 7700 HLA-B alleles. Bw4/Bw6: 4723 the
same and 2 different (B\*27:165 and B\*47:03, asparagine at 80 with L82 and R83, Bw6 in IPD); since
then the rule gives Bw4 only with isoleucine or threonine at 80, and these two get no group.

## References

- Horowitz A et al. Class I HLA haplotypes form two schools that educate NK cells in different
  ways. Sci Immunol 2016;1:eaag1672. doi:10.1126/sciimmunol.aag1672
- Gumperz JE et al. Conserved and variable residues within the Bw4 motif of HLA-B make separable
  contributions to recognition by the NKB1 killer cell-inhibitory receptor. J Immunol
  1997;158:5237-5241
- Khakoo SI et al. HLA and NK cell inhibitory receptor genes in resolving hepatitis C virus
  infection. Science 2004;305:872-874
