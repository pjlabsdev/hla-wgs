# Switches

Environment variables of `hla-wgs`. The defaults are the validated configuration; the switches are
for experiments, debugging and tests. Every switch that is set is written into the header of the
[run log](log.md) (`environment_set`), and every switch that can change a result is listed there with
its default (`defaults`). A test checks that every variable the program reads is on this page or on
the [start file](start-file.md) page, and that every switch of the first table is in `defaults`.

## Switches that can change the result

| Variable | Effect |
|---|---|
| `GENES` | comma-separated genes to type (default: all 26) |
| `HLA_TGRP` | lead a certain two- or three-field call needs (default 4; `6` as before 1.2) |
| `HLA_F401=0` | fourth field 01 needs the full lead of 4 like any other allele |
| `HLA_FIELD1=0` | the allele group is not withheld when a competitor of another group is nearly as good (lead below 1, or below 4 with a new base inside an exon) |
| `HLA_DRBREL=0` | the DRB1 exon refinement does not see the reads of DRB3/4/5 |
| `HLA_REP4=0` | a fourth field that differs from its nearest four-field rival only in the length of a repeat is released even without reads that span the repeat (the behaviour of 1.2.0); with the rule on, it needs at least 3 spanning reads with its length and three times as many as with the rival's, except for a fourth field 01 while `HLA_F401` is on |
| `HLA_KEEP_DELETED=1` | keep the names that hla.dat lists without sequence (deleted or renamed). Before 1.3, build-db imputed each of them as a copy of the first full allele of its gene (198 in IPD-IMGT/HLA 3.66, e.g. C*15:05:02:02 = C*01:02:01:01), which took the second field from carriers of that allele; they are now left out when building and when loading an older database |
| `HLA_NOFREQ=1` | no population frequency prior: every two-field group starts equal, and the common groups of the population data do not join the exon refinement |
| `HLA_PADF1=0` | an allele stored without its ends gets no flank from its first-field group |
| `HLA_PAD_MIN` | an allele more than this many bases shorter than another allele of its gene gets that allele's flank (default 8; 1.0 used 20) |
| `HLA_PAD1` | flanks are borrowed in one step only, not from an allele that was padded itself |
| `HLA_NONOVEL` | skip the new-allele examination |
| `HLA_NOKNOWN` | do not rename a call to the database allele that its new sites describe |
| `HLA_NOREP` | skip the repeat-length examination |
| `HLA_NOBIG` | count long insertions and deletions per base instead of as one event |
| `HLA_NOEXT` | do not extend clipped read ends when looking for new sites |
| `HLA_NOBLIND` | do not report stretches without reads (`blind`) |
| `HLA_NOFIRM` | a site carried by the pairs of one allele is not moved from `either` to that allele |
| `HLA_NOPARA` | do not discount reads that fit a paralogous gene better |
| `HLA_NOPHASE` | do not phase sites shared by both alleles |
| `HLA_NOV20` | skip the phase-conflict check of new sites |
| `HLA_NMIN` | reads a new site needs (default 5, 4 below 18x, 3 below 12x) |
| `HLA_NOV_EDGE` | distance from a gene end within which a new site needs 90 % of the reads (default 15) |
| `HLA_UNPH` | also cut the fourth field when a sibling allele differs only at positions without phase information (fewer wrong, clearly fewer certain calls) |
| `HLA_UNSTHIN=0` | old rule for unsupported database bases: also in stretches with fewer than half the usual reads |
| `HLA_PHASE`, `HLA_BREAK` | experimental phase and break-point rules, off by default |
| `HLA_REPV` | `MINLEN:FRAC[:MINSPAN[:GENES]]` marks long repeats whose length too few reads confirm as unverified (caps the call at 3 fields); default `20:0:1:DRB1`, `0` = off (old behaviour) |
| `HLA_FULLKMERS` | use all panel 21-mers in the FASTQ prefilter, also those inside the repeat mask (slower, the behaviour before 1.1) |
| `HLA_MASK` | repeat mask file instead of `panel.fa.mask.bed` |
| `HLA_MASKUNIQ` | 21-mers that occur nowhere else in the genome (lines `own` of the mask) a read pair needs so that it counts for a gene although both mates lie in a repeat; default 3, `0` = off (old behaviour) |
| `HLA_MASKUNIQ_MM` | mismatches such a pair may have on the gene, both mates together (default 3) |
| `HLA_SUPP=0` | BAM/CRAM: leave out supplementary records on the ALT and HLA contigs (old behaviour); by default they stand in for a mate whose primary record lies outside the regions |
| `HLA_PLACES=0` | GRCh38 BAM/CRAM without ALT contigs, GRCh37 BAM/CRAM: do not read the [places outside the MHC](places.md) (old behaviour) |
| `HLA_REPJOIN=0` | look at repeats that touch each other, such as (GT)n(GA)n, one by one only (old behaviour) |
| `HLA_PHPRIOR=0` | two phases that the reads hardly tell apart have no lead at fields 2 and 3 (old behaviour); by default the lead is what reads and allele frequencies say together |
| `HLA_SIBLEAD=0` | an allele the exon refinement put in place of the one of stage B has no lead at field 4 (old behaviour); by default its lead against the alleles with the same first three fields counts |
| `HLA_PAIRALT=X` | a rival pair that differs in both alleles, such as the same sites handed out the other way round, counts in the lead when it is less than X behind the call (default 0.5; 0: never, old behaviour). It does not count when assembled haplotypes (`data/f4_counts.tsv`, 296 haplotypes) carry the alleles of the call clearly more often than those of the rival |
| `HLA_HP10=0` | an insertion or deletion in a run of 6 to 12 equal bases needs 80 % of the own and 40 % of the shared reads also when ten or more reads show it (old behaviour); by default the share of any other change is enough then |
| `HLA_KCAND=0` | MICA, MICB, TAP1, TAP2, DMA, DMB, DOA, DOB: do not add the 12 alleles whose whole sequence the reads of the gene show best to the candidates (old behaviour); `all`: add them for every gene |
| `HLA_MICF3=0` | MICA, MICB, HFE: field 3 becomes certain like in the other genes (old behaviour). By default it needs the leads of a four-field call and no new site, because in these genes it stands for changes outside the exons |
| `HLA_PHASEMIN=N` | DMA to TAP2: when another pair of alleles has the same exon bases, combined differently, and the two alleles have N or more new sites, only the fields common to both pairs are certain (default 8, `0` = off). `HLA_PHASEALL=1`: check this in every gene |
| `HLA_SWAP=0` | do not compare a call with the same bases handed out the other way round where the record of the other allele is borrowed from a relative, or where that allele has new sites (old behaviour). By default a tie stops at three fields, and a sibling that fits clearly better is named |
| `HLA_PSEUDO=0` | alleles whose record holds a stretch of a pseudogene (`data/pseudogene_like.tsv`) are as likely as any other of their group (old behaviour) |
| `HLA_ONECOPY=0` | a gene with one copy (DRB3, DRB4, DRB5, HLA-H, HLA-K) keeps the new sites found with the pair of alleles it was typed with (old behaviour); by default they are searched again with the reported allele alone |
| `HLA_SHARE=X` | share of the reads that fit both alleles from which on a base exchange is a new site (default 0.3; 0.35: old behaviour). Below 0.35 it withholds the fourth field only, also inside an exon |
| `HLA_OWNREF=0` | report a new base also for an allele whose own reads do not carry it (at most a quarter of at least five) |
| `HLA_OWNALL=0` | a new base that all of at least four own reads of an allele carry needs the usual share of all reads (old behaviour) |
| `HLA_EDGESUB=0` | base exchanges among the last 15 bases of a class I gene need 90 % of the reads (old behaviour) |
| `HLA_REPLOSE=0` | do not doubt a repeat length that no read of this allele spans while at least seven others show another length, nor, in the DRB genes, one that most of the few spanning reads contradict (old behaviour) |
| `HLA_REPHALF=0` | do not doubt a repeat length that fewer than half of the reads show (old behaviour) |
| `HLA_BLINDMIN=N` | bases of a gene without any read from which on the fourth field is withheld (default 200; up to 1.4.0: 300); 60 for alleles that assembled haplotypes mostly carry with a change (`data/f4_changed.tsv`) |
| `HLA_FLANKS=0` | without the bases around the class I genes of GRCh38 (`data/flanks_class1.fa`) as decoys (old behaviour); with them a read from just outside HLA-B no longer counts as a new site of HLA-C |
| `HLA_PARTRIVAL=1` | an allele described only in part whose bases all stand in the called allele counts as its rival (old behaviour) |
| `HLA_DECOYS` | repeat element file instead of `repeat_decoys.fa` |
| `HLA_PANEL_N` | alignments per read against the panel (default 100) |
| `HLA_PANEL_G` | chained sequences per gene (default 25) |
| `HLA_PANEL_C` | smallest chain score (default 25) |
| `HLA_PANEL_S` | score a panel hit needs (default 70) |
| `HLA_PANEL_SE` | score of a hit that runs over the end of the panel sequence (default 60) |
| `HLA_PANEL_MW` | minimizer window for read seeds (default 11; 1 looks up every k-mer) |
| `HLA_PANEL_FULL` | reseed with every k-mer when the best chain covers less than this percentage of the read (default 80) |
| `HLA_PANEL_W` | also count a mate for genes within this many points of its best alignment (default 0) |
| `HLA_PANEL_CLIP` | bases a mate may be clipped where the gene sequence goes on (default 0 = no rule) |
| `HLA_PANEL_B` | pairing bonus (default 33) |
| `HLA_PANEL_RESCUE=0` | no mate rescue |
| `HLA_PANEL_RS` | score a rescued mate needs (default as `HLA_PANEL_S`) |
| `HLA_PANEL_RW` | mate rescue for genes within this many points of the best hit of the other mate (default 40) |
| `HLA_PAIR` | mate rule: a gene keeps a pair only if both mates hit it or the other mate may lie beyond the end of the sequence (`dropped_mate_rule` in the log) |
| `HLA_PANEL_Q` | mismatches at bases below this quality cost less (default 0 = off) |
| `HLA_RESCUE_V` | shared 11-mers a rescue stretch needs (default 3) |
| `HLA_RESCUE_BAND` | indel margin of the banded rescue alignment (default 24; 0 = whole window) |
| `HLA_LPLUR=0` | long reads: majority instead of plurality consensus |
| `HLA_LSPAN=0` | long reads: rank haplotypes by all reads, not by spanning reads |
| `HLA_LEXON=0` | long reads: name the nearest allele by the whole gene, not by its exons first |
| `HLA_LMERGE=0` | long reads: no joint consensus of groups that name the same allele |
| `HLA_LMU` | long reads: new unsure sites that keep two such groups apart (default 2) |

## Switches with the same result

| Variable | Effect |
|---|---|
| `HLA_PAD_CACHE` | file for the padding cache (default `pad_cache.tsv.gz` next to `hladb.json.gz`; `0` switches it off), see [database folder](database.md) |
| `HLA_IO_RETRIES` | retries after an input I/O error (default 6); damaged content is not retried but reported at once ([HW-E015](errors.md#hw-e015)) |
| `HLA_FQ_SERIAL=1` | gzip FASTQ: R1 and R2 are decoded and parsed one after the other in one thread (the behaviour of 1.2.0) instead of on two decoder and two parser threads |
| `HLA_FQ_BGZF=1` | BGZF FASTQ (blocked gzip, as written by bgzip and most sequencer software): blocks are inflated in parallel on all cores instead of on one decoder thread per file. The output is the same either way. Off by default: on a 30x genome on ten cores it did not shorten the run measurably and used 4 % more CPU time (`validation/results/fastq_bgzf`) |
| `HLA_EXT_AD=0`, `HLA_RESCUE_AD=0` | row-wise instead of anti-diagonal alignment kernels (slower) |
| `HLA_WGS_LANG` | `de` or `en`: language of the result page ([html](html.md)) |
| `HLA_BUILTIN_REF=0` | a CRAM needs its reference FASTA again, as before; by default GRCh38 and GRCh37 decode with the [built-in reference](build-refpack.md), with the same reads or an error |

## Debugging output

| Variable | Effect |
|---|---|
| `HLA_TRACE` | genes to follow in the run log, as `--trace` ([run log](log.md#following-one-gene)) |
| `HLA_SAVE_READS` | prefix for a FASTQ copy of the read pairs that pass the panel prefilter |
| `HLA_ALNSTAT` | alignment statistics on stderr ([aligner](../aligner.md#measuring)) |
| `HLA_ALNBIG` | every large alignment matrix on stderr |
| `HLA_TDBG` | time of each stage per gene on stderr |
| `HLA_CMP`, `HLA_CMPZ` | `GENE\|alleleA\|alleleB`: the reads that tell two candidates apart; `HLA_CMPZ` adds a third allele's score |
| `HLA_DRBDUMP` | per read the DRB allele that explains it best |
| `HLA_NOVDBG` | `GENE:POS`: the evidence for one position of the new-site examination |
| `HLA_REPDUMP` | every repeat with the length changes seen in reads |
| `HLA_REP4DBG` | per called allele the fourth-field rival and the repeats in which the two differ only in length |
| `HLA_THINDBG` | coverage classes of the thin-stretch rule |
| `HLA_LONG_TIME` | long reads: time per gene family |

## Building the repeat mask

| Variable | Effect |
|---|---|
| `HLA_MASKFRAC` | with `--from`: fraction of a k-mer's occurrences that must lie in masked intervals (default 0.8) |
| `HLA_MASKNOCOPY` | with `--from`: recompute unchanged alleles too instead of copying their intervals |

## Tests and build

| Variable | Effect |
|---|---|
| `HLA_TEST_IO_FAULT` | tests only: simulate I/O errors on the input |
| `HLA_PROPS` | tests only: run the random property tests of the aligner this many times longer |
| `HLA_WGS_COMMIT` | set by `build.rs` at build time: the commit shown in the log and by the MCP `version` tool |

The switches of the start files (`HLA_WGS_DB`, `HLA_WGS_RELEASE`, `HLA_WGS_LONG`,
`HLA_WGS_NO_UPDATE`, `HLA_WGS_HOME`) are on the [start file](start-file.md) page; those of
`hla-wgs-validate` in [validation](../../validation/README.md).
