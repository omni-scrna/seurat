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

## Profiling (optional)

`pca` and `cluster` entrypoints have profiled twins, `pca-prof` and `cluster-prof`, which run the
same R script under [denet](https://github.com/btraven00/denet): `denet --json run
pca.R`. denet must be on `PATH` in the job's environment. With `--json` the JSONL trace
(CPU, memory, threads) goes to stdout and the script's own output to stderr; under
omnibenchmark both land in the job's log. The script runs with the same arguments and
writes the same outputs, and the exit code is the script's.

Phases are logged by the vendored obkit logger (`src/obkit_logger.R`).

## Conda environment export

```sh
pixi run export-env
```

Exports the resolved environment to `envs/seurat.yml`. The environment is named after the repo root folder.
