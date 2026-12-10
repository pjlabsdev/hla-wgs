# Result page again

    hla-wgs html PREFIX.json

Writes `PREFIX.html` again from `PREFIX.json`, for example after an update of the program that
changed the page. Nothing is typed again. The page is described in [output](../output.md); its
language follows `HLA_WGS_LANG` or `LANG` and can be switched on the page.

When `PREFIX.kir-ligands.json` lies next to it and was written for this result (by
[kir-ligands](kir-ligands.md) with `PREFIX` as its output prefix), the page also shows the KIR
receptor-ligand pairs. Pairs written for another run of the same prefix are left out.

When `PREFIX.details.json` lies next to it, the page also shows the box plots of the reads per
exon position of every called allele ([output](../output.md)).

Errors: HW-E021 (not a result file), HW-E020 (cannot write), see [error codes](errors.md).
