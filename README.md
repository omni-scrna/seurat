# Seurat

Seurat-backed module for omnibenchmark scRNA pipelines.

## Setup

```sh
pixi install
pixi run check
```

`pixi run check` loads all runtime libraries and prints `OK`. Run it after install to confirm the environment is healthy.

Run the unit tests with `pixi run -e dev test`.

## Usage

### Gene selection (`select` entrypoint)

Selects highly variable genes from normalized expression data using Seurat's VST method.

```sh
pixi run Rscript select.R \
  --rawdata_h5ad <rawdata.h5ad> \
  --normalized_h5 <normalized.h5> \
  --filtered_cellids <cellids.txt.gz> \
  --filtered_featureids <featureids.txt.gz> \
  --properties_info <properties.yaml> \
  --selection_type <seurat_vst|seurat_vst_batch|mixhvg> \
  --number_selected <int> \
  --output normalized_selected_h5=<path.h5>
```

The batch column comes from `batch_var` in `properties_info`.

**Selection types:**

- `seurat_vst` — VST on all cells jointly (`FindVariableFeatures`)
- `seurat_vst_batch` — VST run per batch, features aggregated with `SelectIntegrationFeatures`
- `mixhvg` — mixture of HVG methods via `mixhvg::FindVariableFeaturesMix`

### kNN (`knn` entrypoint)

Seurat's `FindNeighbors` on any module's embedding, written in the layout the other
kNN modules write, so any clustering module can read it. The graph is Seurat's own:
no other tool's edge weights are rebuilt here.

```sh
pixi run Rscript knn.R --embedding_tsv <embedding.tsv> --n_neighbors 20 --random_seed 0 \
  --output neighbors_h5=<dir>/<name>_neighbors.h5
# distances:      kNN graph (n_neighbors - 1 neighbours per cell, itself excluded), Euclidean
# connectivities: Seurat's SNN graph (Jaccard of the neighbour sets, pruned below prune.SNN)
# --n_neighbors is Seurat's k.param (counts the cell itself); optional, at FindNeighbors'
# defaults: --nn_method annoy|rann, --n_trees 50, --prune_snn 1/15; --n_dims 0 = every PC
# --corrected_tsv and --output neighbors_corrected_h5=... for an integrated embedding
# --random_seed is required by the stage but does not change the graph: FindNeighbors takes no
# seed and Seurat's annoy index is deterministic (seeds 0 and 1 give identical files at 10k cells)
# phases (obkit-events.jsonl): load, knn, distances, write
```

### Clustering (`cluster` entrypoint)

`FindClusters` on the `connectivities` of any module's neighbour graph.

```sh
pixi run Rscript cluster.R --neighbors_h5 <neighbors.h5> --flavor leiden --resolution 1.0 --random_seed 1 \
  --leiden_method igraph --n_iter 2 --output clusters_tsv=<dir>/<name>_clusters.tsv
```

- `--flavor`: `louvain_original`, `louvain_multilevel_refinement`, `slm` or `leiden`.
- `--leiden_method` (optional, for `leiden`): `leidenbase`, Seurat's default, or `igraph`. Seurat passes the edge weights to igraph but not to leidenbase, so the clusters differ at the same `--resolution`.
- `--n_iter` (optional): `FindClusters`' `n.iter`, default 10.

`r-igraph` is pinned below 2.3: from 2.3.0 to at least 2.3.4, the graph conversion Seurat uses for `igraph` needs memory for cells x cells values ([igraph/rigraph#2626](https://github.com/igraph/rigraph/issues/2626), fixed but not yet released).

## Conda environment export

```sh
pixi run export-env
```

Exports the resolved environment to `envs/seurat.yml`. The environment is named after the repo root folder.
