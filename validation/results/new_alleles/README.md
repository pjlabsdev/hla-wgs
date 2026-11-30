# Full-length genes of the assemblies that no database allele has

```
hla-wgs-validate new-alleles DBDIR dev80=newg/dev80.txt:truth/truth4.tsv \
    hgsvc59=lr/hgsvc_all59.txt:truth/truth4_hgsvc.tsv ho30=newg/ho4.txt:truth/truth4.tsv
```

IPD-IMGT/HLA 3.66, 18 genes, the 169 genomes of the validation (338 haplotypes). Of 5262
haplotype-genes whose core exons were found, 824 carry a full-length gene that equals no database
allele:

| Kind | Distinct | Haplotypes |
|---|---|---|
| `new_noncoding`: coding sequence of a known full-length allele, introns or UTR differ (new fourth field) | 150 | 538 |
| `new_coding`: no allele with the same exons | 21 | 284 |
| `first_full_gene`: coding sequence of alleles the database holds without introns only | 2 | 2 |

- Most new non-coding alleles are in DRB1 (34), HLA-B (25), DPB1 (15) and DQA1 (11).
- Only two haplotypes give the first full gene of an allele known from its exons alone
  (DRB3\*02:02:34, DQB1\*05:02:02): nearly every allele that occurs in these genomes already has a
  full-length entry.
- `new_coding` is dominated by the pseudogenes and DRB3/4/5 whose nearest database allele is far.

This is why hla-wgs reports the positions at which the reads differ from the named allele: about one
gene copy in six of these genomes is not in the database at full length. `new_alleles.tsv` lists
kind, gene, nearest names (allele names only, no sequences), number of haplotypes and sets.
Annotations of the same public assemblies by other groups may list the same sequences; this table is
the view of this validation and is not a submission to IPD-IMGT/HLA.
