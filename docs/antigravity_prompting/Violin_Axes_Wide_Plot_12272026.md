# Prompt log - December 27, 2026

## Prompts
1. Catch-up on repo state; keep Docker image, git commits, prompts, and plans up to date going forward.
2. The "seuart" spelling in the Docker Hub repo name is intentional. Do NOT commit `.github/` or `tags`.
3. Without changing the app much:
   - Violin plot: start at 0 (no density below 0), like Seurat's VlnPlot.
   - DimPlot/FeaturePlot: toggle to turn all x/y axes on/off.
   - Add a 5th plot slot that spans the full width (for plots with many x-axis features).

## Follow-up prompts (same day)
4. Axes toggle fixes: hide tick labels too; hide x/y label, axis title size and tick size options when axes are off.
5. Drop unused factor levels in all metadata on upload.
6. Drag-and-drop group order for Violin/Dot (group_by), ClusterDistrBar X axis, and legend order for ClusterDistrBar and DimPlot. Unchosen groups go to the end, never dropped.
7. DotPlot: reorder features; manual colors = Min/Mid/Max + midpoint (default 0). DimPlot: toggle to label cluster names. Remove "Apply" buttons for manual group colors (auto-update).
8. Heatmap tab rebuild (leaving Visualization tab untouched): per-cell expression heatmap with gene Z-score across all cells as default; manual Min/Mid/Max color gradient with midpoint default 0; drag-and-drop gene and group ordering; row and column gaps with editable block labels; optional max cells per group downsampling; group annotation color bar; single full-width heatmap; export (png/pdf/jpg/svg, width/height/dpi).
9. Heatmap tab fixes: populate Group Cells By dynamically from metadata (with "Default" + categorical columns, matching DimPlot) and update heatmap in real time (removed "Generate Heatmap" button).
