# dndsR 0.4.1 (draft; not released)

A bug-fix release for two data-integrity defects. Intended scientific defaults are unchanged, and the real-genome regression outputs are byte-identical; errors are new where a run would otherwise mix up genes or genomes.

- **Fixed: gene IDs could be silently altered.** In v0.2.0 to v0.4.0, sequence names that look like numbers or dates could turn `query_id` or `subject_id` values in `_dnds.tsv` into `NA` or other values while the run succeeded, or stop it with a join error. `calculate_dnds` now uses temporary identifiers inside and restores your names; files of discarded sequences and codon alignments read by the McDonald-Kreitman step keep your names too. A table whose IDs do not match the inputs is never written, and an existing damaged table produces a warning.
- **Fixed:** commands that read dN/dS tables keep `query_id`, `subject_id` and gene ID columns as the exact text, including a gene named `NA`.
- **Fixed: one genome could silently replace another** in batch `extract_cds` when two inputs had the same file name; it now stops and says so.
- **Clearer error** for repeated sequence names, which already failed.

**If you used v0.2.0 to v0.4.0:** check your tables ([advisory](../advisories/gene-id-integrity.md)). Rerun any table that fails with `--overwrite`.
