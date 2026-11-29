# dndsR 0.4.1 (draft; not released)

A bug-fix release for one data-integrity defect. No other behaviour, default or numeric result changes.

- **Fixed: gene IDs could be silently altered.** In v0.2.0 to v0.4.0, sequence names that look like numbers or dates could turn `query_id` or `subject_id` values in `_dnds.tsv` into `NA` or other values while the run succeeded, or stop it with a join error. `calculate_dnds` now uses temporary identifiers inside and restores your names; files of discarded sequences and codon alignments read by the McDonald-Kreitman step keep your names too. A table whose IDs do not match the inputs is never written, and an existing damaged table produces a warning.
- **Fixed:** commands that read dN/dS tables keep `query_id`, `subject_id` and gene ID columns as text.
- **Clearer error** for repeated sequence names, which already failed.

**If you used v0.2.0 to v0.4.0:** check your tables ([advisory](../advisories/gene-id-integrity.md)). Rerun any table that fails with `--overwrite`.
