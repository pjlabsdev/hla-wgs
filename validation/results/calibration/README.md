# Measured error of released calls

How often a call that hla-wgs releases to k fields was wrong, per gene, in 169 genomes with
assembly truth: 80 HPRC development samples (`dev80_main`), 59 HGSVC3 samples (`hgsvc59_main`) and
30 held-out HPRC samples (`ho30`), typed with the program of 1.3.0. The program reports these rates
with every released call (`measured_error` in `PREFIX.json`, line in the allele box of
`PREFIX.html`); the table is compiled in from `error_by_gene.tsv`.

```
SAMPLES=newg/dev80.txt     T4OUT=truth/truth4.tsv       GENES=26 HLA_OBS=obs_dev.tsv hla-wgs-validate eval23 DEV_DIR
SAMPLES=lr/hgsvc_all59.txt T4OUT=truth/truth4_hgsvc.tsv GENES=26 HLA_OBS=obs_hg.tsv  hla-wgs-validate eval23 HGSVC_DIR
SAMPLES=newg/ho4.txt       T4OUT=truth/truth4.tsv       GENES=26 HLA_OBS=obs_ho.tsv  hla-wgs-validate eval23 HO_DIR
hla-wgs-validate calib . dev80=obs_dev.tsv hgsvc59=obs_hg.tsv ho30=obs_ho.tsv
```

The observation files are stored gzipped (`gunzip -k obs_*.tsv.gz` before `calib`). They hold
sample, gene, fields, lead, right and released per judged copy, no allele names.

Results:

- All genes pooled, released calls wrong: two fields 1 of 4980 (0.02 %), three fields 9 of 4719
  (0.19 %), four fields 40 of 3841 (1.04 %, 95 % interval 0.77 to 1.41 %).
- Four fields per gene: from 0 of 317 (HLA-A, at most 1.20 %) to 8 of 53 (DRB1, 15.1 %, 7.9 to
  27.1 %) and 2 of 17 (DRB5).
- `heldout_check.tsv`: for all 52 gene/field rows the held-out rate (HGSVC3 and ho30) is not above
  the upper end of the interval measured on the development set alone. A rate from the development
  data did not understate the error on other genomes.
- `lead_bins.tsv`: above a lead of about 10 the error rate of released four-field calls does not
  fall with a larger lead (1.31 % at 15 to 20, 1.12 % at 20 to 30, 1.03 % at 30 to 50). The
  remaining errors are not chance near-ties that more reads would resolve, but systematic cases
  (repeat lengths, phase at the 3′ end, truth limits). The lead decides whether a field is
  released; the measured rate per gene is the better statement of how far to trust it.
- The eight added genes (MICA, MICB, TAP1, TAP2, DMA, DMB, DOA, DOB) are not in this assembly
  truth; they have no measured rate and report none.
