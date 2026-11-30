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
| KIR2DL2 | inhibitory | C1 (HLA-C, asparagine 80); C2 | strong; weak |
| KIR2DL3 | inhibitory | C1 | strong |
| KIR3DL1 | inhibitory | Bw4 on HLA-B or HLA-A with isoleucine 80; with threonine 80 | strong; weak |
| KIR3DS1 | activating | Bw4 with isoleucine 80 | reported |
| KIR3DL2 | inhibitory | HLA-A3 and HLA-A11 (A\*03, A\*11) | peptide-dependent |
| KIR2DS2 | activating | HLA-A\*11 | peptide-dependent |
| KIR2DL4 | activating | HLA-G | reported |

The ligand group comes from the HLA protein (`ligand` in `PREFIX.json`: residues 80, 82 and 83 of
HLA-A, -B and -C) and counts only when the HLA call is certain to two fields. A receptor counts when
kir-wgs reports at least one copy of the gene. An inhibitory KIR that meets a strong ligand in the same
genome is listed under `inhibitory_kir_with_strong_ligand` (the natural killer cells that carry it are
licensed); the others under `inhibitory_kir_without_strong_ligand`.

When no ligand was found but an allele of a gene that could carry it (HLA-C for C1 and C2, HLA-A and
-B for Bw4, HLA-A for A3/A11, HLA-G) is certain to fewer than two fields or missing, the absence is not
known: the state is then `receptor, ligand unknown` or `no receptor, ligand unknown`, and such an
inhibitory KIR is listed under `inhibitory_kir_ligand_unknown` instead of being called unlicensed.
The other states are `receptor and ligand`, `receptor without ligand`, `ligand without receptor` and
`neither`. HLA-B\*73:01 carries the C1 epitope (Horowitz et al. 2016) but is not counted as a C1
ligand here.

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
  ligand alleles, state).
- `OUTPREFIX.kir-ligands.json` (schema `hla-wgs.kir-ligands.v1`): the same with the KIR names, the two
  lists of inhibitory KIR, `hla_b_m21` and the references.
- The table and the two lists are also printed.

Binding strength differs between alleles and depends on the presented peptide; the table gives the
groups as published. Research use only.

## Errors

`HW-E001` for missing arguments, `HW-E021` when a file cannot be read or is not a result of the
right program, `HW-E020` when the output cannot be written ([error codes](errors.md)).
