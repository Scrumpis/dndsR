# Draft upstream issue for orthologr (not filed; the maintainer decides)

**Title:** `dNdS()` corrupts sequence IDs that look like dates or numbers (silent `NA`s)

**Versions:** orthologr 0.4.3 with data.table 1.18.6.1 (also 0.4.2 with data.table 1.18.0).

**What happens:** `substitutionrate()` (Comeron) reads each pair's gestimator output with `data.table::fread()` and default type detection, so `query_id`/`subject_id` take whatever type the name looks like. When the per-pair tables are combined, the first column type wins and other IDs are coerced to `NA`, or the later join on `query_id` fails.

**Reproducible example (synthetic data):** [`orthologr-id-repro.R`](../../tools/dev/validation/orthologr-id-repro.R).

```
plain names        subject_id: sa sb sc sd            (correct)
one subject "1-3-1"  subject_id: 1-03-01 NA NA NA     (no error)
one query "2019-03-01"  Error: Can't join `x$query_id` (<IDate>) with `y$query_id` (<character>)
```

**Suggested fix:** pass `colClasses = list(character = 1:2)` (or equivalent) to the `fread()` calls that read IDs in `substitutionrate()`, and check other readers of ID columns (`diamond()` and `blast()` already pass `colClasses`; please confirm the ID columns are character there).
