# Building the built-in CRAM reference

    hla-wgs build-refpack OUT.bin.gz GENOME.fa...

A CRAM file stores most read bases as differences to the reference it was compressed against, so
decoding needs that reference at the place of each read. hla-wgs reads only the MHC region (with
its ALT and HLA contigs) and the unmapped reads, so it carries exactly these reference bases inside
the program (`data/refpack.bin.gz`). A CRAM against GRCh38 or GRCh37 is then typed without a
reference FASTA.

This command builds that file from the assemblies' FASTA files (each with its `.fai` index). The
shipped file was built from GRCh38 with ALT and HLA contigs (`Homo_sapiens_assembly38.fasta`, the
same sequences as `GRCh38_full_analysis_set_plus_decoy_hla` and hs38DH) and from GRCh37
(`Homo_sapiens_assembly19.fasta`, chromosome 6, the same sequence as hs37d5 and hg19):

| Contigs | What is kept |
|---|---|
| chr6 / 6 | the MHC window that hla-wgs reads, plus 100 kb on each side |
| HLA-* | whole contig (525) |
| chr6 ALT contigs of the MHC | whole contig (16) |
| decoy contigs and other chromosomes | the [places outside the MHC](places.md), plus 400 bases on each side |

11.3 MB, 579 contigs. For every contig the file also holds its length and the MD5 of its whole
sequence, so the contigs of a CRAM header are recognised by their `M5` tag (by name and length
when the tag is missing), with and without `chr`.

## How a CRAM is decoded without FASTA

- Every header contig is given in full length: the built-in bases where known, byte 0 elsewhere.
- The bundled noodles-cram (`vendor/noodles-cram`, one change, see its `PATCH.md`) checks the MD5
  of every slice that lies inside the known bases, as with a FASTA, and skips the check for slices
  that reach into the unknown part.
- A read whose decoded bases contain byte 0 used reference bases that are not built in. hla-wgs
  then stops with [HW-E017](errors.md#hw-e017) instead of typing wrong bases. So a run without
  FASTA gives the same reads as with the FASTA, or it stops.
- A CRAM against another reference (its MHC contigs are not in the file) also stops with HW-E017;
  give the reference FASTA as last argument then.

Checked: two 1000 Genomes 30x CRAMs (HG00438, HG00621, GRCh38, MHC, ALT and HLA contigs) and one
GRCh37 CRAM (HG00096, MHC) give byte-identical read pairs with and without FASTA
(`hla-wgs extract`); `HLA_BUILTIN_REF=0` restores the old behaviour (FASTA required).
