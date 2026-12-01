# Parallel BGZF inflation of FASTQ input: timing

Question: does inflating BGZF blocks on all cores (`HLA_FQ_BGZF=1`) shorten a run from FASTQ?

- Program: commit 7a270e5, the same binary for both variants; `parallel` is the block-parallel
  reader, `serial` the one decoder thread per file.
- Input: HG001 30x (NovaSeq, PCR-free), R1 and R2 as BGZF, 361,142,741 pairs, on the internal disk.
- Machine: Apple M5 (Mac17,3), 10 cores, 16 GB. Runs with `nice`, 300 s pause between runs,
  1-minute load before each start 1.2 to 2.8.
- Runs 1 to 3 and runs 4 to 10 are two sessions (4.5 h apart on 2026-12-01).

`runs.tsv` holds every run. The `.tsv`, `.conf.tsv` and `.novel.tsv` results of all ten runs are
byte-identical.

## Result

The wall time rose from run to run within a session (about 17 s per run, the machine warming
up), so raw means are biased by the order. A linear model over the eight runs with 10 threads
(one base value per session, a common trend per run, the effect of the variant) gives:

| | parallel minus serial |
|---|---|
| wall time | -6.3 ± 3.9 s (of about 360 s; not significant) |
| user CPU time | +126 ± 11 s (about 4 %) |
| system CPU time | 60.6 s against 26.5 s (means) |
| peak memory | 2.81 GB against 2.35 GB (means) |

With 8 threads (one pair, last in the series) parallel took 8 s longer.

The read filter, not the decompression, limits the run on this machine. The parallel reader is
therefore off by default and stays available as `HLA_FQ_BGZF=1`.

Limits: one machine, one genome, eight runs; an effect below about 2 % cannot be excluded in
either direction.
