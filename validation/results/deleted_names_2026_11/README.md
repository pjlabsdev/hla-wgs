# Names without sequence in hla.dat (November 2026)

IPD-IMGT/HLA keeps deleted and renamed names in `hla.dat` as records without sequence, for
example `C*15:05:02:02` ("Sequence shown to be in error and renamed C*15:05:02:01 (July 2025)",
`SQ Sequence 0 BP`). build-db up to 1.2.0 imputed each of them like an exon-only allele. With no
exon to compare, every full allele of the gene had distance 0, so the record became a copy of
the first full allele of its gene under a wrong name: `C*15:05:02:02` = `C*01:02:01:01`,
`DQA1*03:01:01:02` = `DQA1*01:01:01:01`. In IPD-IMGT/HLA 3.66 there are 198 such names
(`names_without_sequence_3.66.txt`).

A sample carrying the first allele of a gene then had a rival of another two-field group with
the same sequence: the lead at field 2 shrank to the prior difference and the call stopped at
the allele group. HG04160 C: `C*01` (lead 3.2 against `C*15:05:02:02`), now `C*01:02:01:01`
(lead 35.0), as in the assembly.

The fix leaves these names out when the database is built and when a database built by an
older version is loaded (genomic sequence empty, or imputed without any exon), so no rebuild is
needed. `HLA_KEEP_DELETED=1` keeps them.

## Before and after [measured]

Same reads, binary and database as `short_read_2026_11` ("new" there = "before" here); "after"
is the database without the 198 names (`bdx` filtered, the same as build-db now writes).
`hla-wgs-validate eval23`, 26 genes.

| Set | Fields | Expected | Before right / released | After right / released | Wrong before | Wrong after |
|---|---|---|---|---|---|---|
| ho30 | 2 | 932 | 889 / 889 | 894 / 894 | 0 | 0 |
| ho30 | 3 | 880 | 842 / 843 | 847 / 848 | 1 | 1 |
| ho30 | 4 | 759 | 683 / 683 | 690 / 690 | 0 | 0 |
| hgsvc59 | 2 | 1824 | 1732 / 1732 | 1738 / 1738 | 0 | 0 |
| hgsvc59 | 3 | 1713 | 1648 / 1650 | 1654 / 1656 | 2 | 2 |
| hgsvc59 | 4 | 1498 | 1326 / 1332 | 1333 / 1339 | 6 | 6 |
| dev80 | 2 | 2479 | 2343 / 2344 | 2347 / 2348 | 1 | 1 |
| dev80 | 3 | 2306 | 2205 / 2211 | 2209 / 2215 | 6 | 6 |
| dev80 | 4 | 1973 | 1768 / 1773 | 1778 / 1783 | 5 | 5 |

- "Wrong" = released minus right; extra calls and calls on new haplotypes are listed in the
  tables and unchanged.
- All 25 changed calls (three sets) are carriers of the first allele of their gene:
  DPA1*01:03:01:01 (10), H*01:01:01:01 (5), DRA*01:01:01:01 (4), DQA1*01:01:01:01 (3),
  C*01:02:01:01, DQB1*05:01:01:01, DRB1*01:01:01:01 (1 each). Each was released at more fields
  after the fix and none at fewer.
- An older database loaded with the fix (panel still holding the copies) gives the same calls on
  HG04160 and HG00408; only the read count of one gene differs by 2.
