# Implementation Plan / Walkthrough - Violin trim, axes toggle, wide Plot 5

| Request | Change |
|---|---|
| Violin starts at 0 | `plot_violin.R`: `geom_violin(trim = TRUE)` so density is clipped to the data range (min 0 for non-negative layers). |
| Axes on/off | `app.R`: "Show X/Y Axes" checkbox (default on), shown only for DimPlot/FeaturePlot. Applied last in `generate_plot` with `p & theme(axis.* = element_blank())` so it overrides size tweaks and also works on patchwork multi-feature plots. |
| 5th wide plot | `app.R`: new `p5` settings tab ("Plot 5 (Wide)"), full-width `column(12)` row under the 2x2 grid, 600px tall.

Verification: `app.R` parses. UI behavior still needs a manual check in the running app.
- Review decisions: axes toggle only for Dim/Feature plots; Plot 5 height 600px; Docker tag TB_12272026.
