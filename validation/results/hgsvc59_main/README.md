# 59 HGSVC3 samples, program of 1.3.0

Same reads, truth (`truth4_hgsvc.tsv`) and database (IPD-IMGT/HLA 3.66) as `hgsvc59_v1.1`, typed
with the program of 1.3.0. The samples were unseen until 1.2.0; since then they have been used to
find errors (the repeat rule `HLA_REP4` was designed on them and on the development samples).

Commands (work folder with `truth/`):

```
SAMPLES=lr/hgsvc_all59.txt T4OUT=truth/truth4_hgsvc.tsv hla-wgs-validate eval6 DIR            # eval6.tsv (table rows)
SAMPLES=lr/hgsvc_all59.txt T4OUT=truth/truth4_hgsvc.tsv hla-wgs-validate eval23 DIR --legacy   # eval23.tsv (table rows)
SAMPLES=lr/hgsvc_all59.txt T4OUT=truth/truth4_hgsvc.tsv GENES=26 hla-wgs-validate eval23 DIR   # eval23_fields.tsv
```

`eval23_fields_noprior.tsv` is the same with the typing run under `HLA_NOFREQ=1` (no population
frequency prior).

- `eval23.tsv`: two fields 1833 / 1833, three fields 1830 / 1833 (as in 1.2.0).
- `eval6.tsv`: certain at four fields 1353, of these 1339 exact (99.0 %; 1.2.0: 1350 / 1334);
  14 not exact (1.2.0: 16), 10 of them beyond long single-base runs and repeats (1.2.0: 11).
  Against 1.2.0: DRA +1, DQA1 +1, DPA1 +2, H +3 exact certain four-field calls (database fix of
  deleted names), F -2 (repeat rule); DRB1 two wrong calls fewer (repeat rule).
- New SNV sites found 742 / 822, reported sites true 885 / 973 (1.2.0 counted 729 and 869 with
  the shifted flank positions, see CHANGELOG).
- `eval23_fields.tsv` against `eval23_fields_noprior.tsv`: released and right at two fields 1738
  against 1731, at three fields 1654 against 1648, at four fields 1333 against 1326; wrong
  released calls (released + extra copies + calls on new haplotypes - right) 2, 4 and 17 at two,
  three and four fields in both.
