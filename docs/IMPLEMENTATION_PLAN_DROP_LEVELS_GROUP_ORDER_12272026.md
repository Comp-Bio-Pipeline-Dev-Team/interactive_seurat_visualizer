# Plan: drop unused levels on upload and add group reordering

> [!NOTE]
> I haven't changed any code for this plan. I'll start once you approve. The earlier axis-toggle fixes are still uncommitted.

## 1. Drop unused levels on upload
- **File:** `app.R`, in the upload handler right after `readRDS` and the Seurat validation (around line 412).
- **Change:** call `droplevels()` on every factor column in `obj@meta.data`, and on `Idents(obj)`. Character and numeric columns are left alone.
- **Runs at upload only.** The `original_obj` and `seurat_obj` copies both get the cleaned object.
- **Notification:** a short message after loading says how many columns had levels dropped, for example "Dropped unused levels in 3 metadata columns".
- **Scope:** the existing symbol-conversion step re-sets `seurat_obj`. It works on the already-cleaned object, so it needs no change.

## 2. Reorder `group_by` for Violin and Dot plots
- **UI:** a "Group Order" control in the "Appearance & Colors" panel, shown for ViolinPlot and DotPlot only.
- **Control type:** a drag-and-drop selectize box, so you can drag the groups into the order you want. It uses Shiny's built-in `drag_drop` selectize plugin, so there are no new packages and no `renv.lock` change.
- **Populating it:** it fills with the levels of the chosen `group_by`, or of the active identity when `group_by` is "Default". It refreshes whenever `group_by` changes.
- **Plot modules:** `plot_violin()` and `plot_dot()` get a new `group_order` argument. They set the group factor levels to that order before plotting.
- **DotPlot:** it currently loops over `unique(groups)`. I'll change it to follow the factor levels so the order is respected.
- **Validators:** `validate_violin_plot_params` and `validate_dot_plot_params` pass the new input through.

## 3. Reorder the X axis (Sample) for ClusterDistrBar
- **UI:** the same drag-and-drop control, labeled "X-Axis (Sample) Order". It's in "Appearance & Colors", and it fills with the levels of `cdb_group1`.
- **Plot module:** `plot_cluster_distribution()` gets a `group1_order` argument. It applies the order to the `Sample` factor.

## 4. Process (after approval)
1. Make the edits, then syntax-check `app.R` and the module files.
2. Update the prompt log and plan docs in `docs/`.
3. Commit the earlier axes fixes first, then this work, as separate commits. `.github/` and `tags` stay out.
4. Build the Docker image `TB_12272026` once Docker access works.

## Decisions from your review
- **Groups left out of the order box** are moved to the end, never dropped.
- **Legend order:**
  - **ViolinPlot:** the legend is the group fill, so it follows the Group Order automatically.
  - **ClusterDistrBar:** a second drag-and-drop box, "Legend (Cluster) Order", fills with the levels of `cdb_group2`. It reorders the stacked bars and the legend together. `plot_cluster_distribution()` gets a `group2_order` argument.
  - **DotPlot:** its legend is the size and color scale, not groups, so there is nothing to reorder there. The group order only changes the Y axis.

## Question
- **DimPlot legend:** you said "the other plots". Should DimPlot get a legend-order box too? If yes, it would be a "Legend Order" control for its `group_by` levels, and I'd add it to the plan.
