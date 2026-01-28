# EpiConfig Shiny App

Interactive Shiny app for exploring EpiConfig topic models and running downstream analyses (motif, GO/GREAT, cCRE overlap).

## What you can do

- Explore topic distributions on UMAPs and heatmaps
- Inspect top words/peaks per topic
- Run motif enrichment, GO/GREAT enrichment, and cCRE overlap
- Download plots and tables

## Quickstart (recommended)

```bash
Rscript -e "install.packages('renv')"
Rscript -e "renv::restore()"
Rscript run_app.R
```

## Quickstart (without renv)

If you prefer not to use `renv`, install dependencies manually and run:

```bash
Rscript run_app.R
```

## Full data download (Zenodo)

The full dataset is too large for GitHub. Download it from Zenodo and place it in the repo root:

1) Download: https://doi.org/10.5281/zenodo.18395596
2) Unzip so you have `data/` and `data_ccre/` next to `global.R`.
3) Confirm your `config.yaml` paths (defaults already match this layout).

## Configuration

Copy `config.example.yaml` to `config.yaml` and edit paths if needed. If `config.yaml`

is missing, the app falls back to `config.example.yaml`.

## Run in RStudio

- Open the project folder
- Open `global.R`, `ui.R`, or `server.R`
- Click **Run App**

## Expected folder structure

```
.
├── data/
├── data_ccre/
├── functions/
├── global.R
├── server.R
├── ui.R
└── config.yaml
```

## Troubleshooting

- Missing packages: run `renv::restore()`.
- Missing data: check `config.yaml` paths and that `data/` and `data_ccre/` exist.
- Large downloads: confirm your unzip produced the correct folder names.
