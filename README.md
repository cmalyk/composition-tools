# composition-tools

Omnibenchmark module for the STA426 composition-bias project
(plan: `omni-scrna/compositon-norm-plan`, api 0.8.0).

| entrypoint    | stage   | what it does |
|---------------|---------|--------------|
| `diff`        | DIFF    | `scrapper::scoreMarkers()` per group (`--groups truth` or `clusters`) on the NORM node's log-normalized matrix; one row per (group, gene) |
| `clust-pairs` | CLUST_X | gather per dataset: ARI between clusterings that differ only in NORM and/or the CLUST seed |

`src/fanin.R` is copied from `omni-scrna/metrics` (reads the gather record).

Not yet run end to end: check `diff.R` against the installed scrapper's
`scoreMarkers()` return value on one small dataset first.
