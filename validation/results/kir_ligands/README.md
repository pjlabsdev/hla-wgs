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
| receptor-ligand pairs (9 per genome) | 1462 | 13 | 8 | 2 |
| inhibitory KIR with or without a strong ligand (5 per genome) | 816 | 5 | 3 | 1 |
| HLA-B -21 genotype | 164 | 1 | 0 | - |

Every wrong statement (`errors.tsv`) comes from the KIR side: KIR2DL2 missed by kir-wgs in three
genomes (6 pairs) and KIR2DS2 in two. No wrong statement comes from an HLA call or from a ligand
rule. "Truth unknown": 2 C1 pairs whose HLA-C haplotype has no database allele with the same exons.

The pairs themselves are taken from Pende et al. 2019 (Front Immunol 10:1179), Moesta et al. 2008,
Hansasuta et al. 2004 and Liu et al. 2014 (`docs/manual/kir-ligands.md`). KIR3DS1, KIR2DL4 with
HLA-G and KIR2DS4 are not listed: their ligands are not decided by the genome or could not be
checked against these assemblies.

`receptor_presence.tsv`: the seven receptors of the pairs, present or absent in the call as in the
KIR truth, split by whether kir-wgs calls the copy number of the gene certain (the flag that the
pairs carry as `receptor_copy_number_certain`). Certain: 1131 of 1136 the same (5 missed genes, the
errors above); not certain: 19 of 19 the same. The flag is passed on as kir-wgs gives it and does
not change a state.
