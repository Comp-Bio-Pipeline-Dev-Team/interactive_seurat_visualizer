library(shiny)
library(Seurat)
library(ggplot2)
library(patchwork)
library(shinythemes)
library(colourpicker)
library(cowplot)

library(MetBrewer)
library(viridis)
library(RColorBrewer)
library(DT)

# Optional Libraries
has_ucell <- requireNamespace("UCell", quietly = TRUE)
if (has_ucell) library(UCell)

options(shiny.maxRequestSize = 10000 * 1024^2)

# ---# Source utility modules
source("color_utils.R")
source("plot_cluster_distribution.R")
source("plot_dimension_reduction.R")
source("plot_feature.R")
source("plot_violin.R")
source("plot_dot.R")
source("ui_landing_page.R")

# --- Group ordering helpers ---
# Reorder factor levels: chosen order first, any remaining levels appended at the end.
reorder_group_levels <- function(x, order) {
  lv <- if (is.factor(x)) levels(x) else sort(unique(as.character(x)))
  new_lv <- c(order[order %in% lv], setdiff(lv, order))
  factor(x, levels = new_lv)
}

apply_group_order <- function(obj, var, order) {
  if (is.null(order) || length(order) == 0) return(obj)
  if (is.null(var) || var == "Default") {
    obj <- SeuratObject::`Idents<-`(obj, value = reorder_group_levels(Idents(obj), order))
  } else if (var %in% colnames(obj@meta.data)) {
    obj@meta.data[[var]] <- reorder_group_levels(obj@meta.data[[var]], order)
  }
  obj
}

# Name unnamed colors by their ORIGINAL level order so reordering keeps each group's color
name_colors_by_level <- function(colors, lv) {
  if (!is.null(colors) && is.null(names(colors)) && length(colors) == length(lv)) {
    names(colors) <- lv
  }
  colors
}

# --- UI Helper ---
plotControlUI <- function(id) {
  ns <- NS(id)
  tagList(
    h4(paste("Settings for Plot", gsub("p", "", id))), 
    
    # Collapsible Section: Plot Type & Data
    tags$div(class = "panel panel-default",
      tags$div(class = "panel-heading", style = "cursor: pointer;", onclick = sprintf("$('#%s-section1').collapse('toggle')", id),
        tags$h5(class = "panel-title",
          tags$i(class = "glyphicon glyphicon-chevron-down", style = "margin-right: 5px;"),
          "Plot Type & Data"
        )
      ),
      tags$div(id = paste0(id, "-section1"), class = "panel-collapse collapse in",
        tags$div(class = "panel-body",
          selectInput(ns("plot_type"), "Plot Type", 
                     choices = c("DimPlot", "FeaturePlot", "ViolinPlot", "DotPlot", "ClusterDistrBar")),
          uiOutput(ns("dynamic_ui"))
        )
      )
    ),
    
    # Collapsible Section: Appearance & Colors
    tags$div(class = "panel panel-default",
      tags$div(class = "panel-heading", style = "cursor: pointer;", onclick = sprintf("$('#%s-section2').collapse('toggle')", id),
        tags$h5(class = "panel-title",
          tags$i(class = "glyphicon glyphicon-chevron-right", style = "margin-right: 5px;"),
          "Appearance & Colors"
        )
      ),
      tags$div(id = paste0(id, "-section2"), class = "panel-collapse collapse",
        tags$div(class = "panel-body",
          fluidRow(
            column(6, selectInput(ns("title_align"), "Title Align", choices = c("Left"=0, "Center"=0.5, "Right"=1), selected=0.5)),
            column(6, uiOutput(ns("pt_size_ui")))
          ),
          
          # Orientation toggle for specific plot types
          uiOutput(ns("orientation_ui")),
          
          # Drag-and-drop group / legend ordering
          uiOutput(ns("order_ui")),
          
          selectInput(ns("color_source"), "Color Source", choices = c("Default", "Palette", "Manual")),
          conditionalPanel(
            condition = sprintf("input['%s'] == 'Palette'", ns("color_source")),
            selectInput(ns("palette_name"), "Palette", 
                       choices = list(
                         "Continuous" = c("viridis", "plasma", "magma", "inferno", "cividis", "Blues", "Reds", "Greens"),
                         "Diverging" = c("RdBu", "RdYlBu", "RdYlGn", "Spectral"),
                         "Discrete" = c("Set1", "Set2", "Set3", "Dark2", "Paired", "Pastel1", "Pastel2", "Accent"),
                         "MetBrewer" = names(MetBrewer::MetPalettes)
                       )),
            checkboxInput(ns("reverse_palette"), "Reverse Palette Order", value = FALSE)
          ),
          conditionalPanel(
            condition = sprintf("input['%s'] == 'Manual'", ns("color_source")),
            uiOutput(ns("manual_color_ui"))
          ),
          
          textInput(ns("custom_title"), "Custom Title (optional)", value = ""),
          fluidRow(
            column(6, numericInput(ns("title_size"), "Title Size", value = 14, min = 8, max = 30)),
            column(6, checkboxInput(ns("show_legend"), "Show Legend", value = TRUE))
          ),
          
          # Legend & Axes Controls
          hr(),
          h5("Legend & Axes"),
          conditionalPanel(
            condition = sprintf("input['%s']", ns("show_legend")),
            selectInput(ns("legend_position"), "Legend Position",
                       choices = c("Right" = "right", "Left" = "left", 
                                  "Top" = "top", "Bottom" = "bottom"),
                       selected = "right")
          ),
          conditionalPanel(
            condition = sprintf("input['%s'] == 'DimPlot' || input['%s'] == 'FeaturePlot'", ns("plot_type"), ns("plot_type")),
            checkboxInput(ns("show_axes"), "Show X/Y Axes", value = TRUE)
          ),
          conditionalPanel(
            condition = sprintf("input['%s'] || (input['%s'] != 'DimPlot' && input['%s'] != 'FeaturePlot')", ns("show_axes"), ns("plot_type"), ns("plot_type")),
            textInput(ns("xlab"), "X-axis Label (optional)", value = ""),
            textInput(ns("ylab"), "Y-axis Label (optional)", value = ""),
            fluidRow(
              column(6, numericInput(ns("axis_title_size"), "Axis Title Size", value = 14, min = 8, max = 30)),
              column(6, sliderInput(ns("axis_text_size"), "Axis Text Tick Size", min = 8, max = 20, value = 10, step = 1))
            )
          )
        )
      )
    )
  )
}


ui <- fluidPage(
  div(style = "display: none;", colourpicker::colourInput("dummy_color_picker", "Dummy")),
  uiOutput("main_ui")
)

# Main app navbar (used when object is loaded)
main_app_navbar <- navbarPage(
  title = "Seurat Interactive Visualizer",
  theme = shinytheme("flatly"),
  id = "main_nav",
  
  header = tagList(
    tags$head(tags$style(HTML("
      .plot-container {
        border: 2px solid transparent;
        transition: border-color 0.3s;
      }
      .plot-container.active-plot {
        border-color: #3498db;
        box-shadow: 0 0 10px rgba(52, 152, 219, 0.3);
      }
      
      /* Sidebar properties */
      .sidebar {
        position: fixed;
        top: 50px;
        left: 0;
        height: calc(100vh - 50px);
        overflow-y: auto;
        overflow-x: hidden;
        width: 25%;
        background-color: #f5f5f5;
        padding: 15px;
        z-index: 100;
      }
      
      /* Ensure colourpicker popups stay above the sidebar! */
      .minicolors-panel {
        z-index: 1050 !important; 
      }
      
      .main-content {
        margin-left: 25%;
        padding: 15px;
      }
      
      /* Smooth scrolling for sidebar */
      .sidebar::-webkit-scrollbar {
        width: 8px;
      }
      
      .sidebar::-webkit-scrollbar-track {
        background: #f1f1f1;
      }
      
      .sidebar::-webkit-scrollbar-thumb {
        background: #888;
        border-radius: 4px;
      }
      
      .sidebar::-webkit-scrollbar-thumb:hover {
        background: #555;
      }
      .nav-tabs { font-weight: bold; }
    "))),
    # Add "Load New Data" button to navbar
    tags$script(HTML("
      $(document).ready(function() {
        var btn = '<li><a href=\"#\" id=\"load_new_data_btn\" class=\"btn btn-warning\" style=\"margin: 8px;\">Load New Data</a></li>';
        $('.navbar-nav').append(btn);
      });
      $(document).on('click', '#load_new_data_btn', function(e) {
        e.preventDefault();
        Shiny.setInputValue('load_new_data', Math.random());
      });
    "))
  ),
  
  tabPanel("Visualization",
  
  sidebarLayout(
    sidebarPanel(
      width = 3,
      class = "sidebar",
      
      # JavaScript to highlight active plot and switch tabs
      tags$script(HTML("
        $(document).on('shiny:inputchanged', function(event) {
          if (event.name === 'settings_tabs') {
            // Remove active class from all
            $('.plot-container').removeClass('active-plot');
            // Add to corresponding plot
            if (event.value === 'Plot 1') $('#plot1-container').addClass('active-plot');
            if (event.value === 'Plot 2') $('#plot2-container').addClass('active-plot');
            if (event.value === 'Plot 3') $('#plot3-container').addClass('active-plot');
            if (event.value === 'Plot 4') $('#plot4-container').addClass('active-plot');
            if (event.value === 'Plot 5') $('#plot5-container').addClass('active-plot');
          }
        });
        
        // Click on plot to activate and switch tab
        $(document).on('click', '.plot-container', function() {
          var plotId = $(this).attr('id');
          var tabName = '';
          if (plotId === 'plot1-container') tabName = 'Plot 1';
          if (plotId === 'plot2-container') tabName = 'Plot 2';
          if (plotId === 'plot3-container') tabName = 'Plot 3';
          if (plotId === 'plot4-container') tabName = 'Plot 4';
          if (plotId === 'plot5-container') tabName = 'Plot 5';
          
          if (tabName) {
            // Switch to the corresponding tab
            $('a[data-value=\"' + tabName + '\"]').tab('show');
            // Highlight the plot
            $('.plot-container').removeClass('active-plot');
            $(this).addClass('active-plot');
          }
        });
        
        // Accordion chevron toggle
        $(document).on('shown.bs.collapse', '.panel-collapse', function() {
          $(this).prev('.panel-heading').find('.glyphicon')
            .removeClass('glyphicon-chevron-right')
            .addClass('glyphicon-chevron-down');
        });
        $(document).on('hidden.bs.collapse', '.panel-collapse', function() {
          $(this).prev('.panel-heading').find('.glyphicon')
            .removeClass('glyphicon-chevron-down')
            .addClass('glyphicon-chevron-right');
        });
      ")),
      
      tabsetPanel(id = "settings_tabs",
        
        tabPanel("Plot 1", plotControlUI("p1")),
        tabPanel("Plot 2", plotControlUI("p2")),
        tabPanel("Plot 3", plotControlUI("p3")),
        tabPanel("Plot 4", plotControlUI("p4")),
        tabPanel("Plot 5 (Wide)", value = "Plot 5", plotControlUI("p5")),
        
        tabPanel("Export",
           br(),
           selectInput("export_target", "Target", choices = c("All Plots", "Plot 1", "Plot 2", "Plot 3", "Plot 4", "Plot 5")),
           selectInput("export_format", "Format", choices = c("png", "pdf", "jpg")),
           numericInput("export_w", "Width", 12), 
           numericInput("export_h", "Height", 10),
           downloadButton("download_plot", "Download")
        )
      )
    ),
    
    mainPanel(
      width = 9,
      class = "main-content",
      textOutput("obj_info"),
      fluidRow(
        column(6, 
          div(style="text-align: center; font-weight: bold; color: #2c3e50; margin-bottom: 5px;", "Plot 1"),
          div(id="plot1-container", class="plot-container", plotOutput("plot1", height="400px"))
        ),
        column(6, 
          div(style="text-align: center; font-weight: bold; color: #2c3e50; margin-bottom: 5px;", "Plot 2"),
          div(id="plot2-container", class="plot-container", plotOutput("plot2", height="400px"))
        )
      ),
      fluidRow(
        column(6, 
          div(style="text-align: center; font-weight: bold; color: #2c3e50; margin-bottom: 5px;", "Plot 3"),
          div(id="plot3-container", class="plot-container", plotOutput("plot3", height="400px"))
        ),
        column(6, 
          div(style="text-align: center; font-weight: bold; color: #2c3e50; margin-bottom: 5px;", "Plot 4"),
          div(id="plot4-container", class="plot-container", plotOutput("plot4", height="400px"))
        )
      ),
      fluidRow(
        column(12,
          div(style="text-align: center; font-weight: bold; color: #2c3e50; margin-bottom: 5px;", "Plot 5 (Wide)"),
          div(id="plot5-container", class="plot-container", plotOutput("plot5", height="600px"))
        )
      )
    )
  )),
  
  
  
  tabPanel("Heatmap",
    sidebarLayout(
      sidebarPanel(
        width = 3,
        h4("Heatmap Settings"),
        selectizeInput("hm_features", "Features (select multiple)", choices = NULL, multiple = TRUE, options = list(
          placeholder = 'Type genes or metadata...'
        )),
        selectInput("hm_group_by", "Group Cells By", choices = NULL),
        selectInput("hm_scaling", "Scaling / Z-score", 
                    choices = c("None (Real Expression)" = "none", 
                                "Row Z-score" = "row")),
        checkboxInput("hm_raster", "Rasterize", value = TRUE),
        hr(),
        h5("Annotation Colors"),
        selectInput("hm_anno_color_source", "Color Source", choices = c("Default", "Palette", "Manual")),
        conditionalPanel(
          condition = "input.hm_anno_color_source == 'Palette'",
          selectInput("hm_anno_palette", "Annotation Palette", 
                      choices = list(
                        "Viridis" = c("viridis", "magma", "plasma", "inferno", "cividis"),
                        "RColorBrewer" = c("Set1", "Set2", "Set3", "Dark2", "Paired", "Pastel1", "Accent"),
                        "MetBrewer" = names(MetBrewer::MetPalettes)
                      ))
        ),
        conditionalPanel(
          condition = "input.hm_anno_color_source == 'Manual'",
          uiOutput("hm_manual_color_ui")
        ),
        
        hr(),
        h5("Dimensions & Aesthetics"),
        fluidRow(
          column(6, numericInput("hm_width", "Width (in)", value = 12, min = 1, max = 50)),
          column(6, numericInput("hm_height", "Height (in)", value = 14, min = 1, max = 50))
        ),
        numericInput("hm_lines_width", "Gap Width", value = 1, min = 0, max = 10, step = 0.1),
        selectInput("hm_palette", "Color Palette", 
                    choices = c("Viridis" = "viridis", "Magma" = "magma", "Plasma" = "plasma", "Inferno" = "inferno", "Cividis" = "cividis", "Spectral" = "Spectral", "RdBu" = "RdBu", "RdYlBu" = "RdYlBu")),
        numericInput("hm_font_size", "Gene Font Size", value = 10, min = 1, max = 20),
        numericInput("hm_legend_font_size", "Legend Font Size", value = 10, min = 1, max = 20),
        br(),
        actionButton("run_hm", "Generate Heatmap", class = "btn-primary btn-block"),
        hr(),
        downloadButton("download_hm", "Download Heatmap", class = "btn-success btn-block")
      ),
      mainPanel(
        width = 9,
        plotOutput("heatmap_plot", height = "800px")
      )
    )
  )
)

server <- function(input, output, session) {
  
  original_obj <- reactiveVal(NULL)
  seurat_obj <- reactiveVal(NULL)
  app_ready <- reactiveVal(FALSE)  # Controls whether to show main app or landing page
  
  # Source landing page server logic (needs access to output, input, session)
  source("server_landing_page.R", local = TRUE)
  
  # Conditional UI rendering
  output$main_ui <- renderUI({
    if (app_ready()) {
      main_app_navbar
    } else {
      landing_page_ui()
    }
  })
  
  # Handle "Load New Data" button click
  observeEvent(input$load_new_data, {
    seurat_obj(NULL)
    original_obj(NULL)
    app_ready(FALSE)
  })

  # === LANDING PAGE SERVER LOGIC ===
  # (Sourced from server_landing_page.R)
  
  
  
  # Upload Seurat object (.rds only)
  observeEvent(input$seurat_file, {
    req(input$seurat_file)
    withProgress(message = "Loading Seurat object...", value = 0, {
      tryCatch({
        path <- input$seurat_file$datapath
        ext <- tolower(tools::file_ext(input$seurat_file$name))
        
        if (ext != "rds") {
          showNotification("Only .rds files are supported", type="error")
          return()
        }
        
        incProgress(0.3, detail = "Reading file...")
        obj <- readRDS(path)
        
        incProgress(0.6, detail = "Validating object...")
        if (!inherits(obj, "Seurat")) {
          showNotification("File is not a valid Seurat object", type="error")
          return()
        }
        
        # Drop unused factor levels (0-cell categories) in all metadata and identities
        n_dropped <- 0
        for (col in colnames(obj@meta.data)) {
          if (is.factor(obj@meta.data[[col]])) {
            before <- nlevels(obj@meta.data[[col]])
            obj@meta.data[[col]] <- droplevels(obj@meta.data[[col]])
            if (nlevels(obj@meta.data[[col]]) < before) n_dropped <- n_dropped + 1
          }
        }
        obj <- SeuratObject::`Idents<-`(obj, value = droplevels(Idents(obj)))
        if (n_dropped > 0) {
          showNotification(paste("Dropped unused levels in", n_dropped, "metadata column(s)"), type="message", duration=4)
        }
        
        # Ensure RNA assay is default
        if ("RNA" %in% Assays(obj)) {
          DefaultAssay(obj) <- "RNA"
        }
        
        incProgress(0.9, detail = "Finalizing...")
        original_obj(obj)
        seurat_obj(obj)
        showNotification("Loaded successfully!", type="message", duration=3)
      }, error = function(e) {
        showNotification(paste("Error loading file:", e$message), type="error")
      })
    })
  })
  
  # --- Convert Ensembl IDs ---
  observeEvent(input$convert_ensembl, {
    req(seurat_obj())
    
    species <- input$ensembl_species
    db_pkg <- if(species == "Human") "org.Hs.eg.db" else "org.Mm.eg.db"
    
    if (!requireNamespace(db_pkg, quietly = TRUE)) {
      showNotification(paste(db_pkg, "is not installed."), type="error")
      return()
    }
    if (!requireNamespace("AnnotationDbi", quietly = TRUE)) {
      showNotification("AnnotationDbi is not installed.", type="error")
      return()
    }
    
    # Load the package dynamically
    library(db_pkg, character.only = TRUE)
    # Get the db object (usually named same as package)
    org_db <- get(db_pkg)
    
    withProgress(message = "Converting IDs...", value = 0, {
      tryCatch({
        obj <- seurat_obj()
        # Get current feature names
        current_ids <- rownames(obj)
        
        # Map IDs
        incProgress(0.2, detail = paste("Mapping", species, "Ensembl to Symbols"))
        mapped_symbols <- AnnotationDbi::mapIds(
          org_db,
          keys = current_ids,
          column = "SYMBOL",
          keytype = "ENSEMBL",
          multiVals = "first"
        )
        
        # Identify features that successfully mapped
        mapped_indices <- !is.na(mapped_symbols)
        num_mapped <- sum(mapped_indices)
        
        if (num_mapped == 0) {
          showNotification("No Ensembl IDs mapped to Symbols.", type="warning")
          return()
        }
        
        # Create new names vector: Use Symbol if mapped, else keep original ID
        new_names <- current_ids
        new_names[mapped_indices] <- mapped_symbols[mapped_indices]
        
        # Handle duplicates (e.g. distinct Ensembl IDs mapping to same Symbol)
        # We make them unique by appending .1, .2 etc.
        incProgress(0.5, detail = "Handling duplicates")
        new_names <- make.unique(new_names)
        
        # Rename features in the object
        # Since RenameGenesSeurat doesn't exist, we create a new assay with swapped counts
        incProgress(0.7, detail = "Updating Seurat Object")
        
        # Get counts matrix
        # Use LayerData if available (Seurat v5), or GetAssayData
        counts_mat <- GetAssayData(obj, layer = "counts")
        
        # Rename rows
        rownames(counts_mat) <- new_names
        
        # Create new assay
        new_assay <- CreateAssayObject(counts = counts_mat)
        
        # Try to bring over 'data' layer if it exists and has same structure
        if ("data" %in% Layers(obj, assay = DefaultAssay(obj))) {
           data_mat <- GetAssayData(obj, layer = "data")
           if (nrow(data_mat) == nrow(counts_mat)) {
             rownames(data_mat) <- new_names
             new_assay <- SetAssayData(new_assay, layer = "data", new.data = data_mat)
           }
        }
        
        # Replace the default assay (usually RNA) with our renamed version
        # It's safer to replace the assay entirely to ensure consistency
        assay_name <- DefaultAssay(obj)
        obj[[assay_name]] <- new_assay
        
        # If there were reductions, they might still have old feature names in loadings
        # For now we keep them but note that feature loadings might be mismatched.
        # Ideally we'd rename rows of Loadings(obj, reduction) as well.
        for (red in Reductions(obj)) {
           loadings <- Loadings(obj, reduction = red)
           if (!is.null(loadings) && nrow(loadings) == length(current_ids)) {
             # Only rename if dimensions match exactly (meaning all features were used)
             # Often PCA uses only variable features, so this might not match exactly.
             # Safe skip for now or we could try matching names.
           }
        }
        
        seurat_obj(obj)
        
        # Force UI updates
        # Ensure all feature dropdowns are updated with new symbols
        all_features <- c(rownames(obj), colnames(obj@meta.data))
        lapply(c("p1","p2","p3","p4","p5"), function(id) {
          updateSelectizeInput(session, paste0(id, "-feature"), choices=all_features, server = TRUE)
        })
        
        showNotification(paste("Renamed", num_mapped, "features to Symbols!"), type="message")
        
      }, error = function(e) {
        showNotification(paste("Conversion Error:", e$message), type="error")
      })
    })
  })
  
  
  
  
  output$obj_info <- renderText({ 
    req(seurat_obj())
    paste(ncol(seurat_obj()), "cells,", nrow(seurat_obj()), "features")
  })
  

  # --- Color Helper (Refactored to use color_utils.R) ---
  get_colors <- function(id, obj, group_var, for_scpubr = FALSE) {
    ns <- function(x) paste0(id, "-", x)
    
    # Get levels for the grouping variable
    levels <- get_group_levels(obj, group_var)
    
    # Use unified color utility function
    colors <- get_plot_colors(input, ns, levels, named = for_scpubr)
    
    return(colors)
  }
  
  # --- Plot Generator ---
  # --- Plot Generator (Refactored to use modular functions) ---
  generate_plot <- function(id, obj) {
    ns <- function(x) paste0(id, "-", x)
    ptype <- input[[ns("plot_type")]]
    req(ptype)
    
    # Get common parameters
    pt_size <- input[[ns("pt_size")]]
    if (is.null(pt_size)) pt_size <- 1
    
    title <- input[[ns("custom_title")]]
    show_legend <- input[[ns("show_legend")]]
    if (is.null(show_legend)) show_legend <- TRUE
    
    flip <- input[[ns("flip_coords")]]
    if (is.null(flip)) flip <- FALSE
    
    # Get assay and layer for expression-based plots
    assay <- input[[ns("assay")]]
    if (is.null(assay)) assay <- "RNA"
    
    layer <- input[[ns("layer")]]
    if (is.null(layer)) layer <- "data"
    
    # Determine the correct grouping variable for color retrieval
    color_group_var <- input[[ns("group_by")]]
    if (ptype == "ClusterDistrBar") {
      color_group_var <- input[[ns("cdb_group2")]]
    }
    
    # Get colors using unified color system
    colors <- get_colors(id, obj, if(is.null(color_group_var)) "Default" else color_group_var)
    
    # Apply user-chosen group / legend order (anything not chosen goes to the end)
    if (ptype %in% c("DimPlot", "ViolinPlot", "DotPlot")) {
      grp_var <- input[[ns("group_by")]]
      if (ptype != "DotPlot") {
        colors <- name_colors_by_level(colors, get_group_levels(obj, if(is.null(grp_var)) "Default" else grp_var))
      }
      obj <- apply_group_order(obj, grp_var, input[[ns("group_order")]])
    } else if (ptype == "ClusterDistrBar") {
      colors <- name_colors_by_level(colors, get_group_levels(obj, input[[ns("cdb_group2")]]))
      obj <- apply_group_order(obj, input[[ns("cdb_group1")]], input[[ns("group_order")]])
      obj <- apply_group_order(obj, input[[ns("cdb_group2")]], input[[ns("legend_order")]])
    }
    
    # Dispatch to appropriate plotting module
    p <- NULL
    
    if (ptype == "ClusterDistrBar") {
      # ClusterDistrBar module
      params <- validate_cluster_distribution_params(input, ns, obj)
      if (!is.null(params)) {
        p <- plot_cluster_distribution(
          obj = obj,
          group1 = params$group1,
          group2 = params$group2,
          colors = colors,
          flip = flip,
          show_counts = isTRUE(params$show_counts),
          count_size = if(is.null(params$count_size)) 3 else params$count_size,
          title = if(isTruthy(title)) title else NULL,
          title_size = input[[ns("title_size")]],
          show_legend = show_legend
        )
      }
      
    } else if (ptype == "DimPlot") {
      # DimPlot module
      params <- validate_dimension_reduction_params(input, ns, obj)
      if (!is.null(params)) {
        p <- plot_dimension_reduction(
          obj = obj,
          reduction = params$reduction,
          group_by = params$group_by,
          split_by = params$split_by,
          colors = colors,
          pt_size = pt_size,
          title = if(isTruthy(title)) title else NULL,
          show_legend = show_legend,
          flip = flip,
          label_clusters = isTRUE(input[[ns("label_clusters")]])
        )
      }
      
    } else if (ptype == "FeaturePlot") {
      # FeaturePlot module
      params <- validate_feature_plot_params(input, ns, obj)
      if (!is.null(params)) {
        
        p <- plot_feature(
          obj = obj,
          features = params$features,
          reduction = params$reduction,
          split_by = params$split_by,
          assay = assay,
          layer = layer,
          colors = colors,
          pt_size = pt_size,
          title = if(isTruthy(title)) title else NULL,
          show_legend = show_legend
        )
      }
      
    } else if (ptype == "ViolinPlot") {
      # ViolinPlot module
      params <- validate_violin_plot_params(input, ns, obj)
      if (!is.null(params)) {
        # Use show_points checkbox to control point display
        show_points <- input[[ns("show_points")]]
        violin_pt_size <- if (!is.null(show_points) && show_points) pt_size else 0
        
        p <- plot_violin(
          obj = obj,
          features = params$features,
          group_by = params$group_by,
          assay = assay,
          layer = layer,
          colors = colors,
          pt_size = violin_pt_size,
          title = if(isTruthy(title)) title else NULL,
          show_legend = show_legend,
          flip = flip
        )
      }
      
    } else if (ptype == "DotPlot") {
      # DotPlot module
      params <- validate_dot_plot_params(input, ns, obj)
      if (!is.null(params)) {
        # For continuous scales, use first/last (or middle for diverging)
        dot_midpoint <- 0
        manual_dot <- identical(input[[ns("color_source")]], "Manual") && !is.null(input[[ns("dot_col_max")]])
        dot_colors <- if (manual_dot) {
          m <- input[[ns("dot_midpoint")]]
          if (!is.null(m) && !is.na(m)) dot_midpoint <- m
          c(input[[ns("dot_col_min")]], input[[ns("dot_col_mid")]], input[[ns("dot_col_max")]])
        } else if(!is.null(colors) && length(colors) >= 2) {
          is_diverging <- !is.null(input[[ns("color_source")]]) && 
                          input[[ns("color_source")]] == "Palette" &&
                          !is.null(input[[ns("palette_name")]]) &&
                          input[[ns("palette_name")]] %in% c("RdBu", "RdYlBu", "RdYlGn", "Spectral")
          
          if (is_diverging && length(colors) >= 3) {
            c(colors[1], "#FFFFFF", colors[length(colors)])
          } else {
            c(colors[1], colors[length(colors)])
          }
        } else {
          NULL
        }
        
        p <- plot_dot(
          obj = obj,
          features = params$features,
          group_by = params$group_by,
          assay = assay,
          layer = layer,
          scale_expression = params$scale_expression,
          colors = dot_colors,
          title = if(isTruthy(title)) title else NULL,
          show_legend = show_legend,
          flip = flip,
          feature_order = input[[ns("feature_order")]],
          midpoint = dot_midpoint
        )
      }
    }
    
    # Apply common customizations to all plots
    if (!is.null(p)) {
      # Apply legend position
      legend_pos <- input[[ns("legend_position")]]
      if (!is.null(legend_pos) && !is.null(input[[ns("show_legend")]]) && input[[ns("show_legend")]]) {
        p <- p + ggplot2::theme(legend.position = legend_pos)
      }
      
      # Apply axis customizations
      xlab_custom <- input[[ns("xlab")]]
      ylab_custom <- input[[ns("ylab")]]
      axis_size <- input[[ns("axis_text_size")]]
      axis_title_sz <- input[[ns("axis_title_size")]]
      
      if (!is.null(xlab_custom) && nchar(xlab_custom) > 0) {
        p <- p + ggplot2::labs(x = xlab_custom)
      }
      if (!is.null(ylab_custom) && nchar(ylab_custom) > 0) {
        p <- p + ggplot2::labs(y = ylab_custom)
      }
      if (!is.null(axis_size)) {
        p <- p + ggplot2::theme(
          axis.text = ggplot2::element_text(size = axis_size),
          axis.text.x = ggplot2::element_text(size = axis_size),
          axis.text.y = ggplot2::element_text(size = axis_size)
        )
      }
      if (!is.null(axis_title_sz)) {
        p <- p + ggplot2::theme(
          axis.title = ggplot2::element_text(size = axis_title_sz, face = "bold"),
          axis.title.x = ggplot2::element_text(size = axis_title_sz, face = "bold"),
          axis.title.y = ggplot2::element_text(size = axis_title_sz, face = "bold")
        )
      }
      
      # Hide x/y axes for DimPlot / FeaturePlot if requested
      if (ptype %in% c("DimPlot", "FeaturePlot") && isFALSE(input[[ns("show_axes")]])) {
        p <- p + ggplot2::theme(
          axis.line = ggplot2::element_blank(),
          axis.line.x = ggplot2::element_blank(),
          axis.line.y = ggplot2::element_blank(),
          axis.text = ggplot2::element_blank(),
          axis.text.x = ggplot2::element_blank(),
          axis.text.y = ggplot2::element_blank(),
          axis.ticks = ggplot2::element_blank(),
          axis.ticks.x = ggplot2::element_blank(),
          axis.ticks.y = ggplot2::element_blank(),
          axis.title = ggplot2::element_blank(),
          axis.title.x = ggplot2::element_blank(),
          axis.title.y = ggplot2::element_blank()
        )
      }
    }
    
    # If p is still NULL, return a message
    if (is.null(p)) {
      return(ggplot() + annotate("text", x=0, y=0, 
                                label="Please configure plot settings", 
                                size=5, color="gray50") + theme_void())
    }
    
    # Apply final customizations
    if (!is.null(input[[ns("title_size")]])) {
      p <- p + theme(
        plot.title = element_text(size=input[[ns("title_size")]], 
                                 hjust=as.numeric(input[[ns("title_align")]]))
      )
    }
    
    return(p)
  }
  
  # --- Dynamic UI ---
  lapply(c("p1","p2","p3","p4","p5"), function(id) {
    ns <- function(x) paste0(id, "-", x)
    
    output[[ns("dynamic_ui")]] <- renderUI({
      req(seurat_obj())
      ptype <- input[[ns("plot_type")]]
      req(ptype)
      
      metas <- c("Default", colnames(seurat_obj()@meta.data))
      reds <- names(seurat_obj()@reductions)  # Fixed: use @reductions not @assays
      assays <- names(seurat_obj()@assays)
      
      # Get only categorical metadata columns for group_by and split_by
      categorical_metas <- c("Default", colnames(seurat_obj()@meta.data)[
        sapply(seurat_obj()@meta.data, function(x) is.factor(x) || is.character(x))
      ])
      
      # Get all features (genes + metadata for UCell)
      all_features <- c(rownames(seurat_obj()), colnames(seurat_obj()@meta.data))
      
      if (ptype == "ClusterDistrBar") {
        tagList(
          selectInput(ns("cdb_group1"), "X Axis (Sample)", choices=categorical_metas[-1]),
          selectInput(ns("cdb_group2"), "Fill (Cluster)", choices=categorical_metas[-1])
        )
      } else {
        tagList(
          if(ptype %in% c("DimPlot","FeaturePlot")) selectInput(ns("reduction"), "Reduction", choices=reds),
          if(ptype %in% c("DimPlot","ViolinPlot","DotPlot")) selectInput(ns("group_by"), "Group By", choices=categorical_metas),
          if(ptype %in% c("DimPlot","FeaturePlot")) selectInput(ns("split_by"), "Split By", choices=c("None", categorical_metas[-1])),
          
          # Assay and Layer selection for plots that use expression data
          if(ptype %in% c("FeaturePlot","ViolinPlot","DotPlot")) tagList(
            hr(),
            h5("Data Selection"),
            selectInput(ns("assay"), "Assay", choices=assays, selected="RNA"),
            selectInput(ns("layer"), "Layer", 
                       choices=c("counts", "data", "scale.data"), 
                       selected="data")
          ),
          
          # DotPlot-specific scaling option
          if(ptype == "DotPlot") tagList(
            radioButtons(ns("dot_scale"), "Expression Scale", 
                        choices=c("Average"="average", "Z-score"="z-score"),
                        selected="average",
                        inline=TRUE)
          ),
          
          # Feature selection
          if(ptype == "DotPlot")
            selectizeInput(ns("feature"), "Features (select multiple)", choices=NULL, multiple=TRUE, options=list(
              placeholder = 'Type to search and select multiple genes...',
              onInitialize = I('function() { this.setValue(""); }')
            ))
          else if(ptype %in% c("FeaturePlot","ViolinPlot")) 
            selectizeInput(ns("feature"), "Feature", choices=NULL, options=list(
              placeholder = 'Type to search genes or metadata...',
              onInitialize = I('function() { this.setValue(""); }')
            )),
          
          # Violin Plot Specific Options
          if(ptype == "ViolinPlot") tagList(
            hr(),
            h5("Violin Plot Options"),
            checkboxInput(ns("show_points"), "Show Individual Points", value = TRUE)
          )
        )
      }
    })
    
    
    # Update feature choices server-side for autocomplete
    # Update feature choices server-side for autocomplete dynamically based on selected assay
    observe({
      req(seurat_obj())
      ptype <- input[[ns("plot_type")]]
      req(ptype)  # Ensure ptype is not NULL
      
      if (ptype %in% c("FeaturePlot","ViolinPlot","DotPlot")) {
        obj <- seurat_obj()
        # Reactive binding to assay selection
        assay_val <- input[[ns("assay")]]
        
        assay_features <- tryCatch({
          if (!is.null(assay_val) && assay_val %in% names(obj@assays)) {
            rownames(obj[[assay_val]])
          } else {
            rownames(obj)
          }
        }, error = function(e) character(0))
        
        all_features <- unique(c(assay_features, colnames(obj@meta.data)))
        updateSelectizeInput(session, ns("feature"), choices=all_features, server = TRUE)
      }
    })
    
    # Point size UI - hide for ClusterDistrBar
    output[[ns("pt_size_ui")]] <- renderUI({
      ptype <- input[[ns("plot_type")]]
      if (is.null(ptype) || ptype != "ClusterDistrBar") {
        sliderInput(ns("pt_size"), "Point Size", min=0.1, max=5, value=1, step=0.1)
      }
    })
    
    # Orientation UI - show for DotPlot, ViolinPlot, ClusterDistrBar
    output[[ns("orientation_ui")]] <- renderUI({
      ptype <- input[[ns("plot_type")]]
      if (!is.null(ptype) && ptype %in% c("DotPlot", "ViolinPlot", "ClusterDistrBar")) {
        tagList(
          checkboxInput(ns("flip_coords"), "Flip to Horizontal", value=FALSE),
          if (ptype == "ClusterDistrBar") tagList(
            checkboxInput(ns("show_counts"), "Show Cell Counts", value=FALSE),
            conditionalPanel(
              condition = "input.show_counts", ns = ns,
              sliderInput(ns("count_size"), "Count Label Size", min=2, max=8, value=3, step=0.5)
            )
          )
        )
      } else if (!is.null(ptype) && ptype == "DimPlot") {
        checkboxInput(ns("label_clusters"), "Label Cluster Names", value = FALSE)
      }
    })
    
    # Group / legend order UI (drag to reorder)
    output[[ns("order_ui")]] <- renderUI({
      req(seurat_obj())
      ptype <- input[[ns("plot_type")]]
      req(ptype)
      obj <- seurat_obj()
      mk <- function(inputId, label, var) {
        lv <- get_group_levels(obj, if (is.null(var)) "Default" else var)
        if (length(lv) == 0) return(NULL)
        selectizeInput(ns(inputId), label, choices = lv, selected = lv, multiple = TRUE,
                       options = list(plugins = list("drag_drop", "remove_button")))
      }
      if (ptype == "DotPlot") {
        feats <- input[[ns("feature")]]
        tagList(
          mk("group_order", "Group Order (drag to reorder)", input[[ns("group_by")]]),
          if (length(feats) > 0) selectizeInput(ns("feature_order"), "Feature Order (drag to reorder)",
                                                choices = feats, selected = feats, multiple = TRUE,
                                                options = list(plugins = list("drag_drop", "remove_button")))
        )
      } else if (ptype == "ViolinPlot") {
        mk("group_order", "Group Order (drag to reorder)", input[[ns("group_by")]])
      } else if (ptype == "DimPlot") {
        mk("group_order", "Legend Order (drag to reorder)", input[[ns("group_by")]])
      } else if (ptype == "ClusterDistrBar") {
        req(input[[ns("cdb_group1")]], input[[ns("cdb_group2")]])
        tagList(
          mk("group_order", "X-Axis (Sample) Order (drag to reorder)", input[[ns("cdb_group1")]]),
          mk("legend_order", "Legend (Cluster) Order (drag to reorder)", input[[ns("cdb_group2")]])
        )
      }
    })
    
    # Manual color UI
    output[[ns("manual_color_ui")]] <- renderUI({
      req(seurat_obj(), input[[ns("color_source")]] == "Manual")
      
      ptype <- input[[ns("plot_type")]]
      grp <- input[[ns("group_by")]]
      
      if (ptype == "ClusterDistrBar") grp <- input[[ns("cdb_group2")]]
      
      if (ptype == "DotPlot") {
        return(tagList(
          colourpicker::colourInput(ns("dot_col_max"), "Max color", value = "#B2182B"),
          colourpicker::colourInput(ns("dot_col_mid"), "Mid color", value = "#FFFFFF"),
          colourpicker::colourInput(ns("dot_col_min"), "Min color", value = "#2166AC"),
          numericInput(ns("dot_midpoint"), "Midpoint value (centers the color scale)", value = 0, step = 0.1)
        ))
      }
      
      if (is.null(grp) || grp %in% c("Default", "None")) {
        lvls <- levels(Idents(seurat_obj()))
      } else {
        lvls <- sort(unique(seurat_obj()@meta.data[[grp]]))
      }
      
      # Combo HTML5 Color Picker + Text field with Apply button and JS Sync
      color_pickers <- lapply(lvls, function(l) {
        safe_l <- make.names(l)
        picker_id <- paste0("col_picker_", safe_l)
        text_id <- paste0("col_text_", safe_l)
        apply_id <- paste0("apply_color_", safe_l)
        
        fluidRow(
          style = "margin-bottom: 5px; align-items: center; display: flex;",
          column(3, tags$strong(paste("Color", l))),
          column(3, tags$input(
            type="color", 
            id=ns(picker_id), 
            value="#808080", 
            style="width:100%; height:34px; border:1px solid #ccc; padding:0; cursor:pointer;",
            oninput = sprintf("var el = document.getElementById('%s'); if(el) { el.value = this.value; el.dispatchEvent(new Event('input', {bubbles: true})); }", ns(text_id))
          )),
          column(6, 
            textInput(ns(text_id), label = NULL, value = "", placeholder = "#808080"),
            tags$script(HTML(sprintf("
              setTimeout(function() {
                var txt = document.getElementById('%s');
                var picker = document.getElementById('%s');
                if(txt && picker) {
                  txt.addEventListener('input', function(e) {
                      if(/^#[0-9A-Fa-f]{6}$/i.test(e.target.value)) {
                          picker.value = e.target.value;
                      }
                  });
                }
              }, 100);
            ", ns(text_id), ns(picker_id))))
          )
        )
      })
      
      if (length(lvls) > 20) {
        div(style="max-height: 400px; overflow-y: auto; padding: 5px; overflow-x: hidden;",
            p(paste("Showing", length(lvls), "inputs (scroll to see all)")),
            color_pickers)
      } else {
        color_pickers
      }
    })
  })
  
  # --- Heatmap Logic ---
  observe({
    req(seurat_obj())
    obj <- seurat_obj()
    all_features <- c(rownames(obj), colnames(obj@meta.data))
    updateSelectizeInput(session, "hm_features", choices = all_features, server = TRUE)
  })
  
  # Update heatmap metadata choices (categorical only)
  observe({
    req(seurat_obj())
    obj <- seurat_obj()
    
    # Get only categorical metadata columns
    categorical_cols <- names(obj@meta.data)[
      sapply(obj@meta.data, function(x) is.factor(x) || is.character(x))
    ]
    
    updateSelectInput(session, "hm_group_by", choices = categorical_cols, 
                     selected = if("seurat_clusters" %in% categorical_cols) "seurat_clusters" else categorical_cols[1])
  })
  
  # Manual annotation color UI
  output$hm_manual_color_ui <- renderUI({
    req(seurat_obj(), input$hm_group_by)
    req(input$hm_anno_color_source == "Manual")
    
    obj <- seurat_obj()
    grp <- input$hm_group_by
    lvls <- sort(unique(as.character(obj@meta.data[[grp]])))
    
    if (length(lvls) > 50) return(p("Too many levels for manual colors"))
    
    lapply(lvls, function(l) {
      safe_l <- make.names(l)
      fluidRow(
        style = "margin-bottom: 5px; align-items: center; display: flex;",
        column(4, tags$strong(paste("Color", l))),
        column(3, tags$input(type="color", id=paste0("hm_col_picker_", safe_l), value="#808080", 
                             style="width:100%; height:34px; border:1px solid #ccc; padding:0; cursor:pointer;")),
        column(5, textInput(paste0("hm_col_text_", safe_l), label = NULL, value = "", placeholder = "#FF0000"))
      )
    })
  })
  
  heatmap_obj <- reactiveVal(NULL)
  
  observeEvent(input$run_hm, {
    req(seurat_obj(), input$hm_features)
    
    withProgress(message = "Generating Heatmap...", value = 0, {
      tryCatch({
        obj <- seurat_obj()
        feats <- input$hm_features
        
        # Check which features exist in the object
        existing_feats <- feats[feats %in% c(rownames(obj), colnames(obj@meta.data))]
        
        # Get data matrix from 'data' layer
        # Handle features that might be metadata vs genes
        gene_feats <- existing_feats[existing_feats %in% rownames(obj)]
        meta_feats <- existing_feats[existing_feats %in% colnames(obj@meta.data)]
        
        if (length(gene_feats) == 0) {
          showNotification("Heatmap currently supports gene features from the 'data' layer", type="error")
          return()
        }
        
        # Extract data
        mat <- as.matrix(GetAssayData(obj, assay = "RNA", layer = "data")[gene_feats, , drop = FALSE])
        
        # Apply manual scaling
        scaling <- input$hm_scaling
        legend_title <- "Expression"
        if (scaling == "row") {
          # Row Z-score: (x - mean(row)) / sd(row)
          mat <- t(apply(mat, 1, function(x) {
            if(sd(x) == 0) return(x - mean(x))
            (x - mean(x)) / sd(x)
          }))
          legend_title <- "Row Z-score"
        }
        # Determine palette and mapping for viridis options
        pal <- input$hm_palette
        option_map <- list(viridis="D", magma="A", plasma="C", inferno="B", cividis="E")
        
        # Custom Heatmap using DoHeatmap requires a Seurat object with the data in scale.data
        # We create a minimal temporary object for this purpose
        tmp_obj <- subset(obj, features = gene_feats)
        tmp_obj <- SetAssayData(tmp_obj, layer = "scale.data", new.data = mat)
        
        # 2. Determine annotation colors FIRST
        anno_source <- input$hm_anno_color_source
        grp <- input$hm_group_by
        lvls <- sort(unique(as.character(obj@meta.data[[grp]])))
        anno_cols <- NULL
        
        if (anno_source == "Palette") {
          anno_pal <- input$hm_anno_palette
          n <- length(lvls)
          if (anno_pal %in% names(option_map)) {
            anno_cols <- viridis::viridis(n, option = option_map[[anno_pal]])
          } else if (anno_pal %in% names(MetBrewer::MetPalettes)) {
            anno_cols <- MetBrewer::met.brewer(anno_pal, n)
          } else {
            max_n <- RColorBrewer::brewer.pal.info[anno_pal, "maxcolors"]
            if (n <= max_n) {
              anno_cols <- RColorBrewer::brewer.pal(n, anno_pal)
            } else {
              anno_cols <- colorRampPalette(RColorBrewer::brewer.pal(max_n, anno_pal))(n)
            }
          }
          if (!is.null(anno_cols)) names(anno_cols) <- lvls
        } else if (anno_source == "Manual") {
          anno_cols <- sapply(lvls, function(l) {
            safe_l <- make.names(l)
            col_text <- input[[paste0("hm_col_text_", safe_l)]]
            col_picker <- input[[paste0("hm_col_picker_", safe_l)]]
            
            if (!is.null(col_text) && trimws(col_text) != "") {
              trimws(col_text)
            } else if (!is.null(col_picker)) {
              col_picker
            } else {
              "#808080"
            }
          })
          names(anno_cols) <- lvls
        }

        # 3. Generate Heatmap with correct colors and gap size
        # DEFINITIVE FIX: Override standard segment defaults to white globally for this call
        orig_segment_color <- get_geom_defaults("segment")$colour
        update_geom_defaults("segment", list(colour = "white"))
        
        p <- tryCatch({
          DoHeatmap(
            tmp_obj, 
            features = gene_feats, 
            group.by = input$hm_group_by, 
            group.colors = anno_cols, 
            draw.lines = TRUE, 
            lines.width = input$hm_lines_width, 
            raster = input$hm_raster,
            size = input$hm_font_size / 2.5
          )
        }, finally = {
          # Restore original default
          update_geom_defaults("segment", list(colour = orig_segment_color))
        })
        
        if (!is.null(p)) {
          # 4. Apply expression color palette
          if (pal %in% names(option_map)) {
            p <- p + scale_fill_viridis(option = option_map[[pal]], name = legend_title)
          } else if (pal %in% c("RdBu", "RdYlBu", "RdYlGn", "Spectral")) {
            p <- p + scale_fill_gradient2(
              low = rev(RColorBrewer::brewer.pal(n = 11, name = pal))[1], 
              mid = "white", 
              high = rev(RColorBrewer::brewer.pal(n = 11, name = pal))[11], 
              midpoint = 0, name = legend_title)
          } else {
            p <- p + scale_fill_gradientn(colors = rev(RColorBrewer::brewer.pal(n = 11, name = pal)), name = legend_title)
          }
          
          # 5. Fix: Change separation lines from grey to white and set background to white
          # Fallback: Intensive search through all list elements for grey/gray and converting to white
          p$layers <- lapply(p$layers, function(l) {
            # 1. Check aes_params
            if (!is.null(l$aes_params$colour) && is.character(l$aes_params$colour)) {
              if (tolower(l$aes_params$colour) %in% c("grey", "gray", "grey50", "gray50", "#7f7f7f", "#808080", "grey80", "gray80")) {
                l$aes_params$colour <- "white"
              }
            }
            # 2. Check geom_params if it exists
            if (!is.null(l$geom_params$colour) && is.character(l$geom_params$colour)) {
              if (tolower(l$geom_params$colour) %in% c("grey", "gray", "grey50", "gray50", "#7f7f7f", "#808080")) {
                l$geom_params$colour <- "white"
              }
            }
            return(l)
          })
          
          p <- p + theme(
            panel.background = element_rect(fill = "white", colour = "white"),
            plot.background = element_rect(fill = "white", colour = "white"),
            panel.grid = element_blank(),
            # Fonts
            axis.text.y = element_text(size = input$hm_font_size),
            legend.text = element_text(size = input$hm_legend_font_size),
            legend.title = element_text(size = input$hm_legend_font_size)
          )
        }
        
        heatmap_obj(p)
        showNotification("Heatmap generated!", type="message")
      }, error = function(e) {
        showNotification(paste("Heatmap error:", e$message), type="error")
      })
    })
  })
  
  output$heatmap_plot <- renderPlot({
    req(heatmap_obj())
    heatmap_obj()
  })
  
  output$download_hm <- downloadHandler(
    filename = function() { paste0("heatmap_", Sys.Date(), ".pdf") },
    content = function(file) {
      req(heatmap_obj())
      ggsave(file, heatmap_obj(), width = input$hm_width, height = input$hm_height, units = "in")
    }
  )
  
  # --- Render Plots ---
  plot_list <- reactiveValues()
  
  observe({
    req(seurat_obj())
    plot_list$p1 <- tryCatch(generate_plot("p1", seurat_obj()), 
                             error=function(e) ggplot() + annotate("text", x=0, y=0, label="Configure plot settings", size=5, color="gray50") + theme_void())
  })
  observe({
    req(seurat_obj())
    plot_list$p2 <- tryCatch(generate_plot("p2", seurat_obj()), 
                             error=function(e) ggplot() + annotate("text", x=0, y=0, label="Configure plot settings", size=5, color="gray50") + theme_void())
  })
  observe({
    req(seurat_obj())
    plot_list$p3 <- tryCatch(generate_plot("p3", seurat_obj()), 
                             error=function(e) ggplot() + annotate("text", x=0, y=0, label="Configure plot settings", size=5, color="gray50") + theme_void())
  })
  observe({
    req(seurat_obj())
    plot_list$p4 <- tryCatch(generate_plot("p4", seurat_obj()), 
                             error=function(e) ggplot() + annotate("text", x=0, y=0, label="Configure plot settings", size=5, color="gray50") + theme_void())
  })
  
  observe({
    req(seurat_obj())
    plot_list$p5 <- tryCatch(generate_plot("p5", seurat_obj()), 
                             error=function(e) ggplot() + annotate("text", x=0, y=0, label="Configure plot settings", size=5, color="gray50") + theme_void())
  })
  
  output$plot1 <- renderPlot(plot_list$p1)
  output$plot2 <- renderPlot(plot_list$p2)
  output$plot3 <- renderPlot(plot_list$p3)
  output$plot4 <- renderPlot(plot_list$p4)
  output$plot5 <- renderPlot(plot_list$p5)
  
  # --- Export ---
  output$download_plot <- downloadHandler(
    filename = function() paste0("seurat_plot_", Sys.Date(), ".", input$export_format),
    content = function(file) {
      tgt <- input$export_target
      p <- if(tgt=="All Plots") (plot_list$p1 + plot_list$p2) / (plot_list$p3 + plot_list$p4) / plot_list$p5
           else if(tgt=="Plot 1") plot_list$p1
           else if(tgt=="Plot 2") plot_list$p2
           else if(tgt=="Plot 3") plot_list$p3
           else if(tgt=="Plot 4") plot_list$p4
           else if(tgt=="Plot 5") plot_list$p5
      
      ggsave(file, p, width=input$export_w, height=input$export_h, device=input$export_format)
    }
  )
}

shinyApp(ui, server)
