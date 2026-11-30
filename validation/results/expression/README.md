# Expression markers of HLA-C and HLA-DPB1

```
hla-wgs-validate expression DBDIR truth validation/results/expression \
    dev=newg/dev80.txt:m13_d hgsvc=lr/hgsvc_all59.txt:m13_h ho=newg/ho4.txt:m13_o
```

IPD-IMGT/HLA 3.66, the 169 genomes of the validation (80 HPRC development, 59 HGSVC3, 30 held-out
HPRC; 338 assembled haplotypes), result folders of hla-wgs 1.3.0. The markers and their sources are
in `src/expr.rs`. Positions and 60-base flanks are those of dbSNP and Ensembl (GRCh38); both agree
base for base.

| Marker | Where | States | Effect (paper) | hla-wgs reads it from |
|---|---|---|---|---|
| rs9277534 | DPB1 3′UTR, chr6:33087030 | A / G | G high, A low HLA-DP expression (Petersdorf 2015) | the called allele's genomic sequence |
| rs67384697 | HLA-C 3′UTR, chr6:31268906-7 | CC (263ins) / C (263del) | 263del disrupts the miR-148a/b site, higher HLA-C expression (Kulkarni 2011) | the called allele's genomic sequence |
| rs2395471 | HLA-C promoter, chr6:31272915 | G / A | A binds Oct1 more strongly, higher HLA-C expression (Vince 2016) | table of assembled haplotypes per two-field allele |

## Truth

The state of every marker in every haplotype is read from the assembly: the 121 or 122 reference
bases around the site are aligned with free ends within 60 kb of the haplotype's HLA-C or DPB1 gene
on both strands (`haplotypes.tsv`, edit distance to the reference window in the last column). All
four markers were found in all 338 haplotypes. A second implementation written
independently (Python with the edlib aligner, not part of the repository) gave the same state and
the same edit distance for all 1352 haplotype and marker pairs.

## Results

**Allele sequence against assembly** (`allele_sequence.tsv`): the state that hla-wgs gives for the
haplotype's true allele equals the assembly in 338 of 338 haplotypes for rs9277534 and in 326 of 326
for rs67384697; for the other 12 the database allele has no own sequence at the site (imputed), and
hla-wgs then reports no state. A state taken from other alleles of the same three fields was wrong
once in 9 (C\*15:02:01:13 in HG00738 carries 263ins, all other C\*15:02 263del), so hla-wgs does not
do that.

**Table for rs2395471** (`rs2395471_by_allele.tsv`, `table_logo.tsv`): IPD-IMGT/HLA sequences do
not reach the promoter site. The state is the same in every haplotype of 27 two-field alleles that
occur at least twice; the table keeps only those. Leaving each genome out in turn, the table of the
other 168 genomes predicts 324 of 338 haplotypes, all 324 right. The same procedure for rs9264942
(35 kb upstream of HLA-C, often used as an HLA-C expression marker) predicts only 132 haplotypes and
3 of them wrong: it is not determined by the HLA-C allele and hla-wgs does not report it.

**Calls of hla-wgs** (`calls.tsv`): genotype of both copies from the alleles called with at least two
fields, against the two assembled haplotypes; table markers with the genome left out.

| Set | rs9277534 right / wrong / none | rs67384697 | rs2395471 |
|---|---|---|---|
| 80 HPRC development | 79 / 0 / 1 | 73 / 0 / 7 | 73 / 0 / 7 |
| 59 HGSVC3 | 59 / 0 / 0 | 57 / 0 / 2 | 54 / 0 / 5 |
| 30 held-out HPRC | 30 / 0 / 0 | 30 / 0 / 0 | 27 / 0 / 3 |

482 genotypes given, 0 wrong (95 % Wilson interval for the error: 0 to 0.8 %). "None": one of the
two called alleles has no own sequence at the site or is not in the table.

**Literature** (`literature.tsv`): every allele group that the papers name for a state was checked
over all database alleles with sequence at the site. Kulkarni 2011 (263ins: C\*03:03, 04:01, 07:01,
07:02; 263del: C\*06:02, 08:02, 12:03, 15:02): 493 of 494 alleles agree, the exception is
C\*15:02:62. Petersdorf 2015 (A: DPB1\*02, 04, 17; G: DPB1\*01, 03, 05, 06, 10, 11, 13, 15, 16, 19):
717 of 718 agree, the exception is DPB1\*03:01:32. hla-wgs reports the state of the allele itself,
so these exceptions are reported as they are.

## rs67384697 in short-read callsets

The 263del allele is in 116 of 338 haplotypes (34 %) here; 1000 Genomes phase 3 gives 37 %, but the
1000 Genomes 30x callset gives 0.05 % and gnomAD genomes 0.06 % (dbSNP, retrieved 2026-11-30). In
the assemblies the deletion sits in a different local sequence than the GRCh38 reference (HLA-C\*07,
263ins), with further differences within a few bases, which is consistent with variant callers
missing it. hla-wgs takes it from the called allele instead.

## References

- Petersdorf EW et al. High HLA-DP expression and graft-versus-host disease. N Engl J Med
  2015;373:599-609. doi:10.1056/NEJMoa1500140
- Kulkarni S et al. Differential microRNA regulation of HLA-C expression and its association with
  HIV control. Nature 2011;472:495-498. doi:10.1038/nature09914
- Vince N et al. HLA-C level is regulated by a polymorphic Oct1 binding site in the HLA-C promoter
  region. Am J Hum Genet 2016;99:1353-1358. doi:10.1016/j.ajhg.2016.09.023. The paper notes that in
  C\*03:04 and C\*08:02 the change from G to A did not raise promoter activity.

Only allele names and states are written here, no sequences.
