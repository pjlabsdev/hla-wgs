# Places outside the MHC

Not every read of an HLA gene lies in the MHC region of a BAM or CRAM. The reference holds one MHC
haplotype. A read from an intron of another haplotype, for example of DRB3, DRB4 or DRB1\*07, may fit a
copy of the same repeat (Alu, L1) on another chromosome better, or a decoy contig that holds a piece
of another MHC haplotype. Up to 1.4.0 hla-wgs did not read these places.

How hla-wgs finds these reads depends on the reference of the file:

| Reference | Where the reads are | What hla-wgs does |
|---|---|---|
| with ALT contigs (GRCh38DH, 1000 Genomes) | bwa writes the primary record elsewhere and a supplementary record on the ALT or HLA contig | takes the whole read from the supplementary record (`HLA_SUPP=0`: off) |
| GRCh38 without ALT contigs, with or without the hs38d1 decoys | only at the other place | reads the places in `data/places_grch38.tsv` (`HLA_PLACES=0`: off) |
| GRCh37 (hg19, hs37d5) | only at the other place | reads the places in `data/places_grch37.tsv` (`HLA_PLACES=0`: off) |

A place that is not in the header of the file is skipped. The reads found there go through the same
filter as all others: a pair counts for a gene only when it fits the gene better than its repeat.

## The lists

`data/places_grch38.tsv` and `data/places_grch37.tsv`, one line per place: contig, length of the contig, start, end (1-based,
inclusive). They hold positions only, no sequence. They were computed once: error-free read pairs (2 x
150 bases, 450 bases apart) were cut from every full-length allele of IPD-IMGT/HLA 3.66 and from the
MHC of 215 haplotypes of the assemblies used for development; the pairs that hla-wgs gives to a gene
were aligned with bwa mem to GRCh38 without ALT contigs plus hs38d1, and to hs37d5 (GRCh37 plus decoys). A place outside the MHC
region is in the list, with 50 bases on each side, when pairs of at least three different alleles or
haplotypes went there; a decoy contig is in it as a whole. On three genomes re-aligned to this
reference the list holds 94 to 95 % of the read pairs that hla-wgs would otherwise miss. For GRCh37 two genomes (HG01884, HG02391) were re-aligned to hs37d5: with the
list every allele is the one from the GRCh38 file with ALT contigs, to the same number of fields; without it
HG01884 lost the fourth field of both DRB3 alleles. A CRAM of HG01884 without reference FASTA gives the same calls.
