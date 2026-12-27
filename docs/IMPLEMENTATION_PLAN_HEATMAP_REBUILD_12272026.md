# Plan (revised): rebuild the Heatmap tab, per-cell expression

> [!NOTE]
> I haven't changed any code for this plan. The Visualization tab stays untouched. Only the Heatmap UI and server code change.

## What changed after your review
- **No aggregation.** The heatmap stays per cell: one column per cell, one row per gene.
- **No cell-size setting, and no square cells.** There are too many cells for that.
- **Z-score default:** each gene is scaled across all cells.
- Your answer on gaps and labels is confirmed: you pick the genes and groups where gaps go, then name each block.

## Approach
I'll replace Seurat's `DoHeatmap` with a custom `ggplot2` heatmap (`geom_raster`). `DoHeatmap` can't split gene rows into gapped blocks or reorder genes freely. The new heatmap is built from the per-cell expression of the selected genes, with cells grouped by the "Group Cells By" column. No new packages are needed.

## Settings (left sidebar)
| Setting | Behavior |
|---|---|
| Features | multi-select genes, as today |
| Group Cells By | any categorical metadata column |
| Gene Order | drag-and-drop, filled from the selected features; anything removed moves to the end |
| Group Order | drag-and-drop, filled from the group levels; anything removed moves to the end. Cells within each group keep their original order. |
| Assay and layer | RNA `data` by default, selectable |
| Scaling | **Z-score per gene across all cells by default**. The other option is no scaling. |
| Color source | Default (blue-white-red for z-score), Palette, or **Manual** |
| Manual colors | **Min, Mid and Max color pickers plus a midpoint value that defaults to 0**, like the dot plot |
| Gaps | "Gap after these genes" picks the genes where a row gap goes. "Gap after these groups" does the same for columns. A "Gap size" number sets the spacing. |
| Block labels | each gap splits the plot into blocks. Each block gets an editable text label, shown as an annotation strip at the top for column blocks and at the side for row blocks. |
| Group annotation bar | the existing color bar above the cells and its annotation color controls, so each group is identifiable |
| Fonts | gene label size, group label size and legend size |

## Display
- **Single heatmap only.** One plot fills the whole main area, at the full width of the window.
- **Update:** the plot is built when you click "Generate Heatmap", as it is now.
- **Large cell counts:** per-cell plots with hundreds of thousands of cells are slow. I'll add an optional "Max cells per group" box, empty by default, which randomly downsamples each group with a fixed seed. Leave it empty to plot every cell.

## Export
- A "Download Heatmap" button, as with the Visualization tab.
- Options: format (png, pdf, jpg or svg), width and height in inches, and dpi for png and jpg.

## Implementation notes
- **Z-score:** computed from the layer for the selected genes only. A gene with zero variance becomes all zeros instead of an error.
- **Gaps:** drawn with `facet_grid(scales = "free", space = "free")`, with `panel.spacing` as the gap size. The strips carry the block labels.
- **Metadata features:** only genes can be plotted, as today. If you select a metadata column, a message says so.
- **Files:** a new `plot_heatmap.R` with the plot function, plus the heatmap sections of `app.R`. The old `DoHeatmap` code is removed.

## Process (after approval)
1. Write `plot_heatmap.R` and update the Heatmap tab UI and server code. Then syntax-check.
2. Update the prompt log and add a plan doc in `docs/`.
3. Commit those files only, leaving `.github/`, `tags` and `tags.lock` out.
4. Docker: I still can't build the image from my account. You'd build it yourself, using `TB_12272026` or a newer tag.

## Question
- Is the optional "Max cells per group" downsampling box fine, with the default of plotting every cell?
