# HLA ligands of the KIR (`hla-wgs kir-ligands`)

```
hla-wgs kir-ligands HLA.json KIR.json OUTPREFIX
```

Puts together the result of hla-wgs (`PREFIX.json`) and of kir-wgs (`PREFIX.json`, schema
`genome.kir.v1`) for the same genome and says, for every killer-cell immunoglobulin-like receptor
(KIR) with a known HLA class I ligand, whether the genome carries the receptor, the ligand, both or
neither. Nothing is typed again; both files must exist.

## Pairs

| Receptor | Kind | Ligand | Binding |
|---|---|---|---|
| KIR2DL1 | inhibitory | C2 (HLA-C, lysine 80) | strong |
| KIR2DS1 | activating | C2 | weak |
| KIR2DL2 | inhibitory | C1 (HLA-C, asparagine 80; HLA-B\*46:01, B\*73:01); C2 | strong; weak |
| KIR2DL3 | inhibitory | C1 | strong |
| KIR3DL1 | inhibitory | Bw4 on HLA-B and on HLA-A\*23, A\*24, A\*32, with isoleucine or threonine 80 | subtype-dependent |
| KIR3DL2 | inhibitory | HLA-A3 and HLA-A11 (A\*03, A\*11) | peptide-dependent |
| KIR2DS2 | activating | HLA-A\*11 | peptide-dependent |

Sources: Pende et al. 2019 (Front Immunol 10:1179) for every pair, with Moesta et al. 2008 for
KIR2DL2 and KIR2DL3, Hansasuta et al. 2004 for KIR3DL2 and Liu et al. 2014 for KIR2DS2; the output
lists them. Not in the table: KIR3DS1 (its direct ligand is the open conformer of HLA-F, the link to
Bw4-80I is a disease association), KIR2DL4 with HLA-G and KIR2DS4, because the genome does not decide
them or they could not be checked against the assemblies. Bw4 of HLA-A\*25 is not counted for
KIR3DL1. Residue 80 of Bw4 is given, but which of the two binds more strongly is not ranked.

The ligand group comes from the HLA protein (`ligand` in `PREFIX.json`: residues 80, 82 and 83 of
HLA-A, -B and -C) and counts only when the HLA call is certain to two fields. A receptor counts when
kir-wgs reports at least one copy of the gene. An inhibitory KIR that meets one of its
ligands in the same genome, other than a weak one (C2 for KIR2DL2), is listed under
`inhibitory_kir_with_strong_ligand`; this is the genetic condition for the licensing of the natural
killer cells that carry it. For KIR3DL1 and KIR3DL2 the binding also depends on the receptor and HLA
subtype and on the peptide, which this list does not judge. The others are listed under
`inhibitory_kir_without_strong_ligand`.

When no ligand was found but an allele of a gene that could carry it (HLA-C and HLA-B for C1, HLA-C for C2, HLA-A
and -B for Bw4, HLA-A for A3/A11) is certain to fewer than two fields or missing, the absence is not
known: the state is then `receptor, ligand unknown` or `no receptor, ligand unknown`, and such an
inhibitory KIR is listed under `inhibitory_kir_ligand_unknown` instead of being called unlicensed.
The other states are `receptor and ligand`, `receptor without ligand`, `ligand without receptor` and
`neither`.

## Validation

For 165 genomes with assemblies of both the MHC and the KIR region (HPRC, HGSVC3), the pairs from the
calls of hla-wgs and kir-wgs were compared with the pairs from the assembled haplotypes
(`hla-wgs-validate kir-ligands-check`, `validation/results/kir_ligands`). The rules themselves were
checked against the protein translation of IPD-IMGT/HLA, the WMDA serology and Horowitz et al. 2016
(`validation/results/ligand_rules`).

`hla_b_m21` is the HLA-B leader dimorphism at position -21 (`M` or `T`, from exon 1 of both HLA-B
alleles, also written per allele as `leader_m21` in `PREFIX.json`). With -21M the HLA-B leader
peptide is presented by HLA-E and educates NKG2A-positive natural killer cells; genomes with T/T
educate them mainly through KIR (Horowitz et al. 2016).

## Output

- `OUTPREFIX.kir-ligands.tsv`: one line per pair (receptor, kind, ligand, binding, receptor copies,
  ligand alleles, state, and whether kir-wgs calls the copy number of the receptor gene certain).
- `OUTPREFIX.kir-ligands.json` (schema `hla-wgs.kir-ligands.v1`): the same with the KIR names, the
  lists of inhibitory KIR, `hla_b_m21` and the references.
- The table and the two lists are also printed.
- When `OUTPREFIX` is the prefix of the hla-wgs result itself (`OUTPREFIX.json` is `HLA.json`), the
  result page `OUTPREFIX.html` is written again with the pairs as a section of their own, in both
  languages. [html](html.md) keeps them as long as they belong to that run. The
  [start file](start-file.md) does this by itself when it finds a kir-wgs result of the same sample.

`receptor_copy_number_certain` (`copy_number_certain` in the table, a small question mark on the
page) repeats `copy_number[].certain` of the kir-wgs result. It does not change a state: a
receptor counts with at least one reported copy. In the 165 genomes of the validation the seven
receptors were present or absent as in the assemblies in 19 of 19 cases with an uncertain copy
number and in 1131 of 1136 with a certain one (`validation/results/kir_ligands/receptor_presence.tsv`).

Both results must come from the same genome. The program cannot test that; it warns when the two
files name different samples, and the page then says so.

Binding strength differs between alleles and depends on the presented peptide; the table gives the
groups as published. Research use only.

## Errors

`HW-E001` for missing arguments, `HW-E021` when a file cannot be read or is not a result of the
right program, `HW-E020` when the output cannot be written ([error codes](errors.md)).
