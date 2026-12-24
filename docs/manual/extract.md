# Extracting the input reads

    hla-wgs extract INPUT.bam|INPUT.cram [REF.fa]

Writes the read pairs that hla-wgs takes from a BAM or CRAM to standard output as interleaved
FASTQ (R1, R2, R1, R2, ...), in the order the typing sees them: the MHC region, its ALT and HLA
contigs, the [places outside the MHC](places.md) and the unmapped reads, mates paired by name. Secondary
records are left out; a supplementary record is used only for a read without a primary record there.
The counts go to standard error.

Used to check that a CRAM decodes to the same reads with the [built-in reference](build-refpack.md)
as with its reference FASTA:

    hla-wgs extract sample.cram GRCh38.fa | md5sum
    hla-wgs extract sample.cram | md5sum
