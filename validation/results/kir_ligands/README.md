# HLA-KIR receptor-ligand pairs against both assembly truths

```
hla-wgs-validate kir-ligands-check DBDIR truth KIRTRUTH validation/results/kir_ligands \
    dev80=newg/dev80.txt:m14_d:KIRCALLS hgsvc59=lr/hgsvc_all59.txt:m14_h:KIRCALLS ho30=newg/ho4.txt:m14_o:KIRCALLS
```

165 genomes with assemblies of the MHC and of the KIR region (78 HPRC development, 57 HGSVC3, 30
held-out HPRC; 4 of the 169 HLA genomes have no KIR truth). HLA calls: hla-wgs of this version on
the 30x reads (`conf.tsv` and `PREFIX.tsv` byte-identical to 1.3.0 for all 169 genomes). KIR calls:
kir-wgs 1.0.0 on the same reads, and the KIR truth from `kir-wgs-validate truth` (validation data of
kir-wgs 1.0.0). HLA truth: the allele of each haplotype whose exons equal the assembly; the ligand is
unknown when no database allele has the same exons. Both truths are put into the result formats and
joined by the same `combine` as the calls.

| | Same | Call says unknown | Wrong | Truth unknown |
|---|---|---|---|---|
| receptor-ligand pairs (11 per genome) | 1620 | 15 | 13 | 167 |
| inhibitory KIR with or without a strong ligand (5 per genome) | 815 | 6 | 3 | 1 |
| HLA-B -21 genotype | 164 | 1 | 0 | - |

Every wrong statement (`errors.tsv`) comes from the KIR side: KIR3DS1 present or absent (5 pairs),
KIR2DL2 missed in three genomes and KIR2DS2 in two. No wrong statement comes from an HLA call or
from a ligand rule. "Truth unknown": the 165 KIR2DL4-HLA-G pairs (the exon projection gives no HLA-G allele usable
here, so the HLA-G side is not checked) and 2 C1 pairs whose HLA-C haplotype has no database allele
with the same exons.
