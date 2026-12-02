# Plan: DRB1 and DQA1 at four fields, scientifically sound (draft, 2 Dec 2026)

Basis: tool comparison, samples 1-18, `eval/drb1_dqa1_4f_fehler.tsv` (32 rows: all 12 four-field
errors of hla-wgs, all 20 DRB1/DQA1 four-field errors of HISAT-genotype).

## What the errors show

1. hla-wgs did not release any of its 12 wrong four-field calls: all have `resolution = 3`
   (safe call three fields). The scoring used the `allele` column (best candidate), which hla-wgs
   itself marks as not certain at four fields. In 7 of 12 cases the truth is hla-wgs's own runner-up
   (`alt4`).
2. 11 of 12 are within the right three-field allele (only HG01884 C differs at the third field).
3. Where the two alleles differ (IPD-IMGT/HLA 3.66, `hla.dat`):
   - length of the database entries (5'/3' UTR present in one entry, missing in the other:
     "UTR:1:indel-459", "UTR:13707:indel-229"); this is an extent difference, not a sequence
     difference over the shared part;
   - short intronic indels in repeats: DQA1 intron 3 4-bp indel in a homopolymer of 6 (HG04187,
     NA18570), DRB1 intron 2 4-6-bp indels (several samples), DRB1 intron 1 1-bp indels in
     homopolymers of 6-7;
   - single intronic SNVs (DRB1 intron 1/2, DQA1 intron 1).
4. DRB1 HG01960/HG01884: 26-33 new sites and margin4 = 0, truth DRB1*13:01:01:10/18: the sample
   carries a DRB1*13:01 that is far from every full-length database entry; four fields are not
   decidable from the database alone.

## Plan

### A. Measure fairly first (no code change)
- Score released calls (`safe_call`, as many fields as hla-wgs releases) and best candidates
  (`allele`) as two separate columns, for all tools that report a confidence; report precision of
  released calls and call rate per gene and field level.
- Compare alleles only over the part both database entries and the truth assembly cover
  (overlap), so that UTR extent is not counted as a sequence difference. Report "decidable over the
  overlap" vs "not decidable" per case.
- Check the two DRB1 rows where a quick count gave released four-field calls that do not match
  (pairing by three fields; to be confirmed with the eval logic).

### B. Find where the signal is (diagnosis, per error)
- For every case: list the distinguishing positions between call and truth (over the overlap), the
  reads covering each position, mapping quality, how many reads span the whole repeat with both
  flanks, and whether the position is in the repeat mask (`panel_mask_3.66.bed`).
- Classify each case: (i) no read evidence possible (extent only), (ii) evidence present but
  repeat/homopolymer length uncertain, (iii) paralog reads (DRB3/4/5, DQA2) mixing in,
  (iv) allele missing from the database (new sites).

### C. Method changes, one per class, each tested separately
- (ii) Repeat-length genotyping for intronic homopolymers/STRs: count only reads that span the
  repeat with >= k anchored bases on both sides; length likelihood with a PCR-free stutter model
  estimated from homozygous samples; decide four fields only if the length posterior clears a
  threshold.
- (iii) Paralog separation: DRB1-specific k-mers vs DRB3/4/5 and DQA1 vs DQA2 in the introns that
  carry the distinguishing sites; down-weight reads whose best paralog hit is as good.
- (iv) New alleles: keep three fields, report the nearest four-field entries and the new sites
  (as now), never force four fields.
- Report the runner-up (`alt4`) with its margin in the result page when four fields are not released.

### D. Validation design (pre-registered, before looking at held-out numbers)
- Design and thresholds only on dev80; held-out: check30 (this comparison) and HGSVC3 59; frozen
  thresholds written into the protocol before the held-out run.
- Targets: released four-field precision >= 99 % per gene (lower 95 % Wilson bound reported),
  call rate as a secondary number; G-group and three-field results must not get worse.
- Truth check where the assembly itself is uncertain at a repeat: confirm with HPRC HiFi reads of
  the same sample (hla-wgs `long` mode and direct read counts), and list disagreements between truth
  and HiFi separately instead of counting them as tool errors.
- Report per class (extent, repeat, paralog, new allele) so that a gain can be traced to its cause.

### E. Order of work
1. A (half a day, reading only), 2. B on the 12 + DRB1/DQA1 cases (one day),
3. C(ii) repeat length (largest class), 4. C(iii), 5. held-out run once, 6. write-up.
