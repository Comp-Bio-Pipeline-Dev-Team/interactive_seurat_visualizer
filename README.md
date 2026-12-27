# Seurat Interactive Visualizer

A comprehensive R Shiny application for interactive visualization and analysis of Seurat single-cell RNA-seq objects.

## Features

### Visualization Tab
- **5-Plot Layout**: 2×2 grid (Plots 1–4) plus a full-width **Plot 5 (Wide)** for plots with many features, with independent settings and click-to-activate controls
- **Plot Types**: DimPlot, FeaturePlot, ViolinPlot, DotPlot, ClusterDistrBar
- **Color Palettes & Manual Controls**: Viridis, RColorBrewer, MetBrewer (with reverse ordering), auto-updating manual group colors, and DotPlot Min/Mid/Max diverging color scale with configurable midpoint
- **Ordering & Aesthetics**: Drag-and-drop group, legend, and feature ordering; X/Y axes toggle for DimPlot/FeaturePlot; cluster name labels for DimPlot; violin plots trimmed to data range (starting at 0 for non-negative layers); orientation flip
- **Data Hygiene**: Automatically drops unused (0-cell) factor levels from metadata and active identities on upload

### Heatmap Tab
- **Per-Cell Expression Heatmap**: Real-time updating single full-width heatmap with per-gene Z-score across all cells as the default (or unscaled expression)
- **Ordering & Gaps**: Drag-and-drop gene and group ordering, customizable row/column gaps with optional editable block labels, and a slim group annotation color bar (with optional label toggle)
- **Colors & Layout**: Default, Palette, or Manual Min/Mid/Max diverging gradient with configurable midpoint; horizontal/vertical flip toggle; gene cell size and plot width/height controls; optional per-group cell downsampling
- **Organized Sidebar & Export**: Collapsible accordion sections and export to PNG, PDF, JPG, or SVG with customizable dimensions and DPI

### File Support
- Seurat objects (`.rds`)

## Quick Start (Docker)

### Option 1: download pre-built docker container (recommended)

The app runs in Docker, with all R packages version controlled  via `renv.lock` for reproducibility.  In this option, there is no need to build the container.  User can used a pre-built container from dockerhub.

```bash
# 1. Download image from DockerHub
sudo docker pull tbrunetti/interactive_seuart_visualizer:TB_12272026

# 2. Run the container on the command line
sudo docker run -d -p 3838:3838 tbrunetti/interactive_seuart_visualizer:TB_12272026

# 3. Access the app by opening your favorite web browser and going to the following link
http://localhost:3838 **or** http://0.0.0.0:3838
```

### Option 2: build docker container and run app

The app runs in Docker, with all R packages pinned via `renv.lock` for reproducibility.

```bash
# 1. Build the image (restores all packages from renv.lock)
sudo docker build -t seurat-shiny-app .

# 2. Run the container
sudo docker run -d -p 3838:3838 --name seurat-app seurat-shiny-app

# 3. Access the app
open http://localhost:3838
```

See [`docs/QUICKSTART.md`](docs/QUICKSTART.md) and [`docs/DOCKER_COMMANDS.md`](docs/DOCKER_COMMANDS.md) for full details.

## Usage Guide

### 1. Upload Your Data
- Click "Browse" in the sidebar
- Select your Seurat object (`.rds`, `.h5ad`, or `.h5seurat`)
- Wait for the upload and validation

### 2. Visualization Tab

#### Configure Plots
- Use the sidebar tabs: **Plot 1**, **Plot 2**, **Plot 3**, **Plot 4**, and **Plot 5 (Wide)**
- Each plot has independent settings:
  - **Plot Type**: Choose from DimPlot, FeaturePlot, ViolinPlot, DotPlot, ClusterDistrBar
  - **Features**: Type to search genes or metadata (autocomplete enabled)
  - **Grouping & Ordering**: Select metadata columns for grouping and drag-and-drop to reorder groups, legends, or DotPlot features
  - **Colors**: Choose Default, Palette (with reverse order), or auto-updating Manual colors (including Min/Mid/Max + midpoint for DotPlot)
  - **Axes & Labels**: Toggle X/Y axes on/off for DimPlot/FeaturePlot, toggle cluster name labels on DimPlot, and customize axis/title sizes

#### Interactive Features
- **Click any plot** to jump to its settings tab
- **Active plot** is highlighted with a bold border

### 3. Heatmap Tab
- Select genes and a grouping metadata column under **Data & Scaling** (updates in real time)
- Expand collapsible sections (**Ordering**, **Expression Colors**, **Gaps, Labels & Annotation**, **Size & Fonts**, **Export**) to customize and download

### 4. Export Tab (Visualization)
- Choose target (single plot 1–5 or All Plots)
- Select format (PNG, PDF, JPG)
- Set dimensions
- Download

## Prerequisites

- Docker (install from [docker.com](https://docker.com))
- All R packages are managed via `renv.lock` — no local R installation required

## Tips & Tricks

- **Large Datasets**: SCpubr automatically uses rasterization for >50,000 cells
- **Many Cell Types**: Manual color picker is scrollable for >20 levels
- **Feature Search**: Start typing in feature boxes for instant autocomplete
- **Split Plots**: Use `split.by` to facet plots by experimental conditions
- **Orientation**: Flip DotPlot/ViolinPlot to horizontal for better readability

## Troubleshooting

**App won't start**: Check that all dependencies are installed via `setup.R`

**Upload fails**: Ensure your file is a valid Seurat object and <10GB

**Plots not updating**: Click the plot to activate it and check its settings tab

**SCpubr errors**: Some metadata combinations may not be supported; try Standard style

## Project Structure

```
interactive_seurat_visualizer/
├── app.R                         # Main Shiny application
├── color_utils.R                 # Unified color palette system
├── plot_dimension_reduction.R    # DimPlot module
├── plot_feature.R                # FeaturePlot module
├── plot_violin.R                 # ViolinPlot module
├── plot_dot.R                    # DotPlot module
├── plot_heatmap.R                # Per-cell Heatmap module
├── plot_cluster_distribution.R   # ClusterDistrBar module
├── ui_landing_page.R             # Landing page UI
├── server_landing_page.R         # Landing page server logic
├── enrichment_backend.R          # Gene enrichment analysis
├── setup.R                       # App initialization helpers
├── renv.lock                     # R package versions (source of truth for Docker)
├── Dockerfile                    # Docker image (builds from renv.lock)
├── docker-compose.yml            # Docker orchestration
└── docs/                         # All documentation (see docs/README.md)
```

See [`docs/README.md`](docs/README.md) for the full documentation index.

## Citation

If you use this app in your research, please cite:
- **Seurat**: Hao et al., Cell (2021)
- **SCpubr**: Blanco-Carmona, E. (2022)
- **UCell**: Andreatta & Carmona, Nat Comput Sci (2021)

## License

MIT License - see LICENSE file for details
