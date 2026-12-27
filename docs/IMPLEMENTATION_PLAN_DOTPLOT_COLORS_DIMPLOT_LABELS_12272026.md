# Plan: dot plot features/colors, DimPlot labels, auto-apply manual colors

> [!NOTE]
> I haven't changed any code for this plan. I'll start once you approve.

## 1. DotPlot: reorder genes/features
- **UI:** a "Feature Order (drag to reorder)" box under Appearance & Colors, next to the existing Group Order box. It uses the same drag-and-drop selectize control and fills with the features you've selected, in the order you picked them.
- **Behavior:** the first feature in the box is at the top of the y axis (or the left, when flipped). Features you remove from the box are moved to the end.
- **Code:** `plot_dot()` gets a `feature_order` argument. The `feature` column becomes a factor with that order.

## 2. DotPlot: manual colors become Min / Mid / Max
When Color Source is "Manual" on a DotPlot, the per-group pickers are replaced with:
- **Max color**: the high end of the scale.
- **Mid color**: the color at the midpoint. It defaults to white.
- **Min color**: the low end of the scale.
- **Midpoint value**: a number that sets where the middle color sits. It defaults to 0.

The scale is `scale_color_gradient2(low, mid, high, midpoint)`. Values from the midpoint up to the max blend toward the max color, and values from the midpoint down to the min blend toward the min color. Average expression is never negative, so with a midpoint of 0 only the mid→max half shows. A z-score scale is where you'd see both halves.

Palette and Default color sources work as they do today.

## 3. DimPlot: label cluster names
- **UI:** a "Label Cluster Names" checkbox (off by default) in Appearance & Colors, for DimPlot only.
- **Plot:** it draws each group's name at the median position of its cells, using `ggplot2::geom_text`. There are no new packages. It follows the Legend Order and the group colors.

## 4. Manual group colors update automatically
- **Remove:** the "Apply" buttons on each group's color row, for every plot type except DotPlot.
- **Behavior:** the plot redraws when you change a color. Shiny's built-in 250ms text debounce stops dragging the color wheel from redrawing on every pixel.
- **Validation:** a half-typed value like `#80` or an invalid color name falls back to gray until it's valid, so the plot doesn't error.
- **Code:** `get_manual_colors_from_inputs()` in `color_utils.R` stops ignoring the picker values and drops the Apply dependencies.

## Process (after approval)
1. Edit the files: `app.R`, `plot_dot.R`, `plot_dimension_reduction.R` and `color_utils.R`. Then syntax-check them.
2. Update the prompt log and add a plan doc in `docs/`.
3. Commit those files only, leaving `.github/`, `tags` and `tags.lock` out.
4. Docker: I still can't build the image from my account, so you'd build `TB_12272026` yourself.

## Question
Your second bullet ended with "…gradient of that color, unless." and stops there. What was the "unless"?
I assumed it meant "unless the data has no values on that side of the midpoint", which `scale_color_gradient2` handles. If you meant something else, tell me and I'll adjust the plan.
