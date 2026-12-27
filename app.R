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
source("plot_heatmap.R")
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

        # Always-open Data & Orientation section
        tags$div(class = "panel panel-default",
          tags$div(class = "panel-heading", style = "cursor: pointer;", onclick = "$('#hm-acc-data').collapse('toggle')",
            tags$h5(class = "panel-title",
              tags$i(class = "glyphicon glyphicon-chevron-down", style = "margin-right: 5px;"),
              "Data & Scaling"
            )
          ),
          tags$div(id = "hm-acc-data", class = "panel-collapse collapse in",
            tags$div(class = "panel-body",
              selectizeInput("hm_features", "Features (genes, select multiple)", choices = NULL, multiple = TRUE, options = list(
                placeholder = 'Type gene names...'
              )),
              uiOutput("hm_group_by_ui"),
              fluidRow(
                column(6, uiOutput("hm_assay_ui")),
                column(6, selectInput("hm_layer", "Layer", choices = c("data", "counts", "scale.data"), selected = "data"))
              ),
              selectInput("hm_scaling", "Scaling / Z-score",
                          choices = c("Row Z-score (across all cells)" = "row",
                                      "None (Real Expression)" = "none"),
                          selected = "row"),
              checkboxInput("hm_flip", "Flip to Horizontal", value = FALSE),
              numericInput("hm_max_cells", "Max cells per group (blank = all)", value = NA, min = 1, step = 50)
            )
          )
        ),

        # Collapsible Accordion: Ordering
        tags$div(class = "panel panel-default",
          tags$div(class = "panel-heading", style = "cursor: pointer;", onclick = "$('#hm-acc-ordering').collapse('toggle')",
            tags$h5(class = "panel-title",
              tags$i(class = "glyphicon glyphicon-chevron-right", style = "margin-right: 5px;"),
              "Ordering"
            )
          ),
          tags$div(id = "hm-acc-ordering", class = "panel-collapse collapse",
            tags$div(class = "panel-body",
              uiOutput("hm_gene_order_ui"),
              uiOutput("hm_group_order_ui")
            )
          )
        ),

        # Collapsible Accordion: Expression Colors
        tags$div(class = "panel panel-default",
          tags$div(class = "panel-heading", style = "cursor: pointer;", onclick = "$('#hm-acc-colors').collapse('toggle')",
            tags$h5(class = "panel-title",
              tags$i(class = "glyphicon glyphicon-chevron-right", style = "margin-right: 5px;"),
              "Expression Colors"
            )
          ),
          tags$div(id = "hm-acc-colors", class = "panel-collapse collapse",
            tags$div(class = "panel-body",
              selectInput("hm_color_source", "Color Source", choices = c("Default", "Palette", "Manual"), selected = "Default"),
              conditionalPanel(
                condition = "input.hm_color_source == 'Palette'",
                selectInput("hm_palette", "Color Palette",
                            choices = list(
                              "Diverging" = c("RdBu", "RdYlBu", "RdYlGn", "Spectral"),
                              "Continuous" = c("viridis", "plasma", "magma", "inferno", "cividis", "Blues", "Reds", "Greens"),
                              "MetBrewer" = names(MetBrewer::MetPalettes)
                            ),
                            selected = "RdBu"),
                checkboxInput("hm_reverse_palette", "Reverse Palette Order", value = FALSE)
              ),
              conditionalPanel(
                condition = "input.hm_color_source == 'Manual'",
                colourpicker::colourInput("hm_col_max", "Max color", value = "#B2182B"),
                colourpicker::colourInput("hm_col_mid", "Mid color", value = "#FFFFFF"),
                colourpicker::colourInput("hm_col_min", "Min color", value = "#2166AC"),
                numericInput("hm_midpoint", "Midpoint value (centers color scale)", value = 0, step = 0.1)
              )
            )
          )
        ),

        # Collapsible Accordion: Gaps, Block Labels & Group Annotation
        tags$div(class = "panel panel-default",
          tags$div(class = "panel-heading", style = "cursor: pointer;", onclick = "$('#hm-acc-gaps').collapse('toggle')",
            tags$h5(class = "panel-title",
              tags$i(class = "glyphicon glyphicon-chevron-right", style = "margin-right: 5px;"),
              "Gaps, Labels & Annotation"
            )
          ),
          tags$div(id = "hm-acc-gaps", class = "panel-collapse collapse",
            tags$div(class = "panel-body",
              uiOutput("hm_row_gaps_ui"),
              checkboxInput("hm_show_row_block_labels", "Show Gene Block Labels", value = FALSE),
              conditionalPanel(
                condition = "input.hm_show_row_block_labels",
                uiOutput("hm_row_block_labels_ui")
              ),
              uiOutput("hm_col_gaps_ui"),
              checkboxInput("hm_show_col_block_labels", "Show Group Block Labels", value = FALSE),
              conditionalPanel(
                condition = "input.hm_show_col_block_labels",
                uiOutput("hm_col_block_labels_ui")
              ),
              numericInput("hm_gap_size", "Gap Size (mm)", value = 2, min = 0, max = 20, step = 0.5),
              hr(),
              h5("Group Annotation Bar"),
              checkboxInput("hm_show_anno_bar", "Show Group Annotation Bar", value = TRUE),
              conditionalPanel(
                condition = "input.hm_show_anno_bar",
                checkboxInput("hm_show_anno_label", "Show Annotation Bar Label", value = TRUE),
                selectInput("hm_anno_color_source", "Annotation Color Source", choices = c("Default", "Palette", "Manual")),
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
                )
              )
            )
          )
        ),

        # Collapsible Accordion: Size & Fonts
        tags$div(class = "panel panel-default",
          tags$div(class = "panel-heading", style = "cursor: pointer;", onclick = "$('#hm-acc-size').collapse('toggle')",
            tags$h5(class = "panel-title",
              tags$i(class = "glyphicon glyphicon-chevron-right", style = "margin-right: 5px;"),
              "Size & Fonts"
            )
          ),
          tags$div(id = "hm-acc-size", class = "panel-collapse collapse",
            tags$div(class = "panel-body",
              numericInput("hm_cell_size", "Gene Cell Size (px)", value = 30, min = 8, max = 150, step = 5),
              fluidRow(
                column(6, numericInput("hm_plot_width", "Plot Width (px, blank=auto)", value = NA, min = 300, max = 4000, step = 50)),
                column(6, numericInput("hm_plot_height", "Plot Height (px, blank=auto)", value = NA, min = 300, max = 4000, step = 50))
              ),
              fluidRow(
                column(6, numericInput("hm_font_size", "Gene Font Size", value = 10, min = 4, max = 24)),
                column(6, numericInput("hm_group_font_size", "Group Font Size", value = 10, min = 4, max = 24))
              ),
              numericInput("hm_legend_font_size", "Legend Font Size", value = 10, min = 4, max = 24)
            )
          )
        ),

        # Collapsible Accordion: Export
        tags$div(class = "panel panel-default",
          tags$div(class = "panel-heading", style = "cursor: pointer;", onclick = "$('#hm-acc-export').collapse('toggle')",
            tags$h5(class = "panel-title",
              tags$i(class = "glyphicon glyphicon-chevron-right", style = "margin-right: 5px;"),
              "Export"
            )
          ),
          tags$div(id = "hm-acc-export", class = "panel-collapse collapse",
            tags$div(class = "panel-body",
              selectInput("hm_export_format", "Format", choices = c("png", "pdf", "jpg", "svg"), selected = "png"),
              fluidRow(
                column(6, numericInput("hm_width", "Width (in)", value = 12, min = 1, max = 50)),
                column(6, numericInput("hm_height", "Height (in)", value = 10, min = 1, max = 50))
              ),
              conditionalPanel(
                condition = "input.hm_export_format == 'png' || input.hm_export_format == 'jpg'",
                numericInput("hm_dpi", "DPI", value = 300, min = 72, max = 600, step = 50)
              ),
              downloadButton("download_hm", "Download Heatmap", class = "btn-success btn-block")
            )
          )
        )
      ),
      mainPanel(
        width = 9,
        div(style = "overflow: auto;", plotOutput("heatmap_plot", height = "auto", width = "auto"))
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
  output$hm_assay_ui <- renderUI({
    req(seurat_obj())
    assays <- names(seurat_obj()@assays)
    selectInput("hm_assay", "Assay", choices = assays,
                selected = if ("RNA" %in% assays) "RNA" else assays[1])
  })

  output$hm_group_by_ui <- renderUI({
    req(seurat_obj())
    obj <- seurat_obj()
    categorical_metas <- c("Default", colnames(obj@meta.data)[
      sapply(obj@meta.data, function(x) is.factor(x) || is.character(x))
    ])
    selectInput("hm_group_by", "Group Cells By", choices = categorical_metas,
                selected = if ("seurat_clusters" %in% categorical_metas) "seurat_clusters" else "Default")
  })

  observeEvent(list(app_ready(), seurat_obj(), input$hm_assay, input$main_nav), {
    req(app_ready(), seurat_obj())
    obj <- seurat_obj()
    assay <- if (!is.null(input$hm_assay) && input$hm_assay %in% names(obj@assays)) input$hm_assay else DefaultAssay(obj)
    gene_choices <- rownames(obj[[assay]])
    prev <- isolate(input$hm_features)
    keep <- if (!is.null(prev)) intersect(prev, gene_choices) else NULL
    updateSelectizeInput(session, "hm_features", choices = gene_choices, selected = keep, server = TRUE)
  })

  # Drag-and-drop Gene Order
  output$hm_gene_order_ui <- renderUI({
    feats <- input$hm_features
    if (is.null(feats) || length(feats) == 0) return(NULL)
    selectizeInput("hm_gene_order", "Gene Order (drag to reorder)",
                   choices = feats, selected = feats, multiple = TRUE,
                   options = list(plugins = list("drag_drop", "remove_button")))
  })

  # Drag-and-drop Group Order
  output$hm_group_order_ui <- renderUI({
    req(seurat_obj(), input$hm_group_by)
    lvls <- get_group_levels(seurat_obj(), input$hm_group_by)
    if (length(lvls) == 0) return(NULL)
    selectizeInput("hm_group_order", "Group Order (drag to reorder)",
                   choices = lvls, selected = lvls, multiple = TRUE,
                   options = list(plugins = list("drag_drop", "remove_button")))
  })

  # Resolved ordered genes & groups (any removed items move to the end)
  hm_ordered_genes <- reactive({
    feats <- input$hm_features
    if (is.null(feats) || length(feats) == 0) return(character(0))
    ord <- input$hm_gene_order
    if (!is.null(ord) && length(ord) > 0) {
      c(ord[ord %in% feats], setdiff(feats, ord))
    } else {
      feats
    }
  })

  hm_ordered_groups <- reactive({
    req(seurat_obj(), input$hm_group_by)
    lvls <- get_group_levels(seurat_obj(), input$hm_group_by)
    if (length(lvls) == 0) return(character(0))
    ord <- input$hm_group_order
    if (!is.null(ord) && length(ord) > 0) {
      c(ord[ord %in% lvls], setdiff(lvls, ord))
    } else {
      lvls
    }
  })

  # Row gaps & editable row block labels
  output$hm_row_gaps_ui <- renderUI({
    genes <- hm_ordered_genes()
    if (length(genes) < 2) return(NULL)
    gap_choices <- head(genes, -1)
    prev <- isolate(input$hm_row_gaps)
    selectizeInput("hm_row_gaps", "Gap after these genes",
                   choices = gap_choices,
                   selected = intersect(prev, gap_choices),
                   multiple = TRUE,
                   options = list(placeholder = "Select genes...", plugins = list("remove_button")))
  })

  output$hm_row_block_labels_ui <- renderUI({
    genes <- hm_ordered_genes()
    gaps <- intersect(input$hm_row_gaps, head(genes, -1))
    if (length(gaps) == 0) return(NULL)
    n_blocks <- length(gaps) + 1
    tagList(lapply(seq_len(n_blocks), function(i) {
      id <- paste0("hm_row_block_lbl_", i)
      prev <- isolate(input[[id]])
      textInput(id, paste("Gene Block", i, "Label"),
                value = if (!is.null(prev)) prev else paste("Gene Block", i))
    }))
  })

  # Column gaps & editable column block labels
  output$hm_col_gaps_ui <- renderUI({
    grps <- hm_ordered_groups()
    if (length(grps) < 2) return(NULL)
    gap_choices <- head(grps, -1)
    prev <- isolate(input$hm_col_gaps)
    selectizeInput("hm_col_gaps", "Gap after these groups",
                   choices = gap_choices,
                   selected = intersect(prev, gap_choices),
                   multiple = TRUE,
                   options = list(placeholder = "Select groups...", plugins = list("remove_button")))
  })

  output$hm_col_block_labels_ui <- renderUI({
    grps <- hm_ordered_groups()
    gaps <- intersect(input$hm_col_gaps, head(grps, -1))
    if (length(gaps) == 0) return(NULL)
    n_blocks <- length(gaps) + 1
    tagList(lapply(seq_len(n_blocks), function(i) {
      id <- paste0("hm_col_block_lbl_", i)
      prev <- isolate(input[[id]])
      textInput(id, paste("Group Block", i, "Label"),
                value = if (!is.null(prev)) prev else paste("Group Block", i))
    }))
  })

  # Manual annotation color UI
  output$hm_manual_color_ui <- renderUI({
    req(seurat_obj(), input$hm_group_by)
    req(input$hm_anno_color_source == "Manual")

    lvls <- hm_ordered_groups()
    if (length(lvls) > 50) return(p("Too many levels for manual colors"))

    lapply(lvls, function(l) {
      safe_l <- make.names(l)
      picker_id <- paste0("hm_col_picker_", safe_l)
      text_id <- paste0("hm_col_text_", safe_l)
      fluidRow(
        style = "margin-bottom: 5px; align-items: center; display: flex;",
        column(4, tags$strong(paste("Color", l))),
        column(3, tags$input(
          type = "color",
          id = picker_id,
          value = "#808080",
          style = "width:100%; height:34px; border:1px solid #ccc; padding:0; cursor:pointer;",
          oninput = sprintf("var el = document.getElementById('%s'); if(el) { el.value = this.value; el.dispatchEvent(new Event('input', {bubbles: true})); }", text_id)
        )),
        column(5,
          textInput(text_id, label = NULL, value = "", placeholder = "#808080"),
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
          ", text_id, picker_id)))
        )
      )
    })
  })

  heatmap_plot_reactive <- reactive({
    req(seurat_obj())
    feats <- input$hm_features
    if (is.null(feats) || length(feats) == 0) {
      return(ggplot() + annotate("text", x = 0, y = 0,
                                 label = "Select one or more genes to display the heatmap",
                                 size = 5, color = "gray50") + theme_void())
    }

    tryCatch({
      obj <- seurat_obj()
      assay <- if (!is.null(input$hm_assay) && input$hm_assay %in% names(obj@assays)) input$hm_assay else DefaultAssay(obj)
      layer <- if (!is.null(input$hm_layer)) input$hm_layer else "data"

      ord_genes <- hm_ordered_genes()
      ord_groups <- hm_ordered_groups()

      # Resolve annotation colors
      anno_source <- input$hm_anno_color_source
      anno_cols <- NULL
      if (isTRUE(input$hm_show_anno_bar) && length(ord_groups) > 0) {
        if (identical(anno_source, "Palette") && !is.null(input$hm_anno_palette)) {
          anno_cols <- get_palette_colors(input$hm_anno_palette, length(ord_groups),
                                          named = TRUE, level_names = ord_groups)
        } else if (identical(anno_source, "Manual")) {
          valid_color <- function(x) {
            tryCatch({ grDevices::col2rgb(x); TRUE }, error = function(e) FALSE)
          }
          anno_cols <- sapply(ord_groups, function(l) {
            safe_l <- make.names(l)
            col_text <- input[[paste0("hm_col_text_", safe_l)]]
            if (!is.null(col_text) && trimws(col_text) != "" && valid_color(trimws(col_text))) {
              trimws(col_text)
            } else {
              "#808080"
            }
          })
          names(anno_cols) <- ord_groups
        }
      }

      # Gather editable block labels
      row_gaps <- intersect(input$hm_row_gaps, head(ord_genes, -1))
      row_block_labels <- if (length(row_gaps) > 0) {
        vapply(seq_len(length(row_gaps) + 1), function(i) {
          val <- input[[paste0("hm_row_block_lbl_", i)]]
          if (is.null(val)) paste("Gene Block", i) else as.character(val)
        }, character(1))
      } else {
        NULL
      }

      col_gaps <- intersect(input$hm_col_gaps, head(ord_groups, -1))
      col_block_labels <- if (length(col_gaps) > 0) {
        vapply(seq_len(length(col_gaps) + 1), function(i) {
          val <- input[[paste0("hm_col_block_lbl_", i)]]
          if (is.null(val)) paste("Group Block", i) else as.character(val)
        }, character(1))
      } else {
        NULL
      }

      plot_heatmap(
        obj = obj,
        features = feats,
        group_by = input$hm_group_by,
        assay = assay,
        layer = layer,
        scaling = if (!is.null(input$hm_scaling)) input$hm_scaling else "row",
        gene_order = ord_genes,
        group_order = ord_groups,
        max_cells_per_group = input$hm_max_cells,
        color_source = if (!is.null(input$hm_color_source)) input$hm_color_source else "Default",
        palette_name = input$hm_palette,
        reverse_palette = isTRUE(input$hm_reverse_palette),
        manual_colors = c(
          if (!is.null(input$hm_col_min)) input$hm_col_min else "#2166AC",
          if (!is.null(input$hm_col_mid)) input$hm_col_mid else "#FFFFFF",
          if (!is.null(input$hm_col_max)) input$hm_col_max else "#B2182B"
        ),
        midpoint = if (!is.null(input$hm_midpoint) && !is.na(input$hm_midpoint)) input$hm_midpoint else 0,
        row_gaps_after = row_gaps,
        col_gaps_after = col_gaps,
        row_block_labels = row_block_labels,
        col_block_labels = col_block_labels,
        show_row_block_labels = isTRUE(input$hm_show_row_block_labels),
        show_col_block_labels = isTRUE(input$hm_show_col_block_labels),
        gap_size = if (!is.null(input$hm_gap_size) && !is.na(input$hm_gap_size)) input$hm_gap_size else 2,
        show_anno_bar = isTRUE(input$hm_show_anno_bar),
        show_anno_label = isTRUE(input$hm_show_anno_label),
        anno_colors = anno_cols,
        flip = isTRUE(input$hm_flip),
        gene_font_size = if (!is.null(input$hm_font_size)) input$hm_font_size else 10,
        group_font_size = if (!is.null(input$hm_group_font_size)) input$hm_group_font_size else 10,
        legend_font_size = if (!is.null(input$hm_legend_font_size)) input$hm_legend_font_size else 10
      )
    }, error = function(e) {
      ggplot() + annotate("text", x = 0, y = 0,
                          label = paste("Heatmap error:", e$message),
                          size = 4.5, color = "firebrick") + theme_void()
    })
  })

  output$heatmap_plot <- renderPlot({
    heatmap_plot_reactive()
  },
  width = function() {
    w_in <- input$hm_plot_width
    if (!is.null(w_in) && !is.na(w_in) && w_in >= 200) return(as.numeric(w_in))
    cell_sz <- if (!is.null(input$hm_cell_size) && !is.na(input$hm_cell_size)) as.numeric(input$hm_cell_size) else 30
    if (isTRUE(input$hm_flip)) {
      n_g <- length(hm_ordered_genes())
      return(max(600, n_g * cell_sz + 250))
    }
    cw <- session$clientData$output_heatmap_plot_width
    if (is.null(cw) || is.na(cw) || cw < 300) 900 else cw
  },
  height = function() {
    h_in <- input$hm_plot_height
    if (!is.null(h_in) && !is.na(h_in) && h_in >= 200) return(as.numeric(h_in))
    cell_sz <- if (!is.null(input$hm_cell_size) && !is.na(input$hm_cell_size)) as.numeric(input$hm_cell_size) else 30
    if (isTRUE(input$hm_flip)) {
      return(700)
    }
    n_g <- length(hm_ordered_genes())
    if (n_g == 0) return(500)
    max(400, n_g * cell_sz + 200)
  })

  output$download_hm <- downloadHandler(
    filename = function() {
      fmt <- if (!is.null(input$hm_export_format)) input$hm_export_format else "png"
      paste0("heatmap_", Sys.Date(), ".", fmt)
    },
    content = function(file) {
      p <- heatmap_plot_reactive()
      req(p)
      fmt <- if (!is.null(input$hm_export_format)) input$hm_export_format else "png"
      dev <- if (fmt == "jpg") "jpeg" else fmt
      w <- if (!is.null(input$hm_width) && !is.na(input$hm_width)) input$hm_width else 12
      h <- if (!is.null(input$hm_height) && !is.na(input$hm_height)) input$hm_height else 10
      dpi_val <- if (!is.null(input$hm_dpi) && !is.na(input$hm_dpi)) input$hm_dpi else 300
      if (fmt %in% c("png", "jpg")) {
        ggsave(file, p, width = w, height = h, units = "in", device = dev, dpi = dpi_val)
      } else {
        ggsave(file, p, width = w, height = h, units = "in", device = dev)
      }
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
