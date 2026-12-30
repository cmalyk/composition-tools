# composition-tools

Omnibenchmark module for the STA426 composition-bias project
(plan: `cmalyk/compositon-norm-plan`, branch `clint/q2`, api 0.8.0).

| entrypoint    | stage   | what it does |
|---------------|---------|--------------|
| `diff`        | DIFF    | `scrapper::scoreMarkers()` per group (`--groups truth` or `clusters`) on the NORM node's log-normalized matrix; one row per (group, gene) |
| `clust-pairs` | CLUST_X | gather per dataset: ARI between clusterings that differ only in NORM and/or the CLUST seed |

`src/fanin.R` is copied from `omni-scrna/metrics` (reads the gather record).

## Status

Both entrypoints, at commit `d83d3bb`, have run end to end in the plan on all
four datasets (sc-mix, pancreas, cb, be1) with both normalizations
(`nr_scrapper`, `nr_scran`), 2 resolutions and 5 Leiden seeds: 80 clusterings,
4 CLUST_X tables (90 pairs each) and 160 DIFF marker tables.

## Output columns

**`clust-pairs`** (`*_cluster_pairs.tsv`): lineage columns of the clustering
(e.g. `data_dataset_name`, `clust_resolution`), then `differs_in`
(`norm`, `seed` or `norm+seed`), `norm_a`, `norm_b`, `seed_a`, `seed_b`,
`n_cells`, `n_clusters_a`, `n_clusters_b`, `ari`.

**`diff`** (`*_markers.tsv.gz`): `group`, `gene`, `mean`, `detected`, and for
each effect (`cohens_d`, `auc`, `delta_mean`, `delta_detected`) the summaries
`_min`, `_mean`, `_median`, `_max`, `_min_rank`. `delta_mean_mean` is the
average log2 fold change against the other groups.

With `--groups truth` the table does not depend on the clustering, so the
copies under different CLUST nodes of one dataset and normalization are identical.
