# BRA (BioRangeAnalyzer Shiny) - User Interface

# Create the UI function
shinyUI(
  navbarPage(
    title = "BRA (BioRangeAnalyzer Shiny)",
    id = "navbar",
    theme = "bootstrap",
    
    # CSS styling
    tags$head(
      tags$style(HTML("
        body {
          font-family: 'Segoe UI', Tahoma, Geneva, Verdana, sans-serif;
          font-size: 14px;
        }
        .navbar {
          font-size: 16px !important;
        }
        .navbar-default .navbar-nav > li > a {
          font-size: 16px !important;
          font-weight: 500 !important;
          color: #ffffff !important;
          padding: 15px 20px !important;
        }
        .navbar-default .navbar-brand {
          font-size: 18px !important;
          font-weight: bold !important;
          color: #ffffff !important;
        }
        .navbar-default {
          background-color: #2c5aa0 !important;
          border-color: #2c5aa0 !important;
          box-shadow: 0 2px 4px rgba(0,0,0,0.1);
        }
        .navbar-default .navbar-nav > li > a:hover,
        .navbar-default .navbar-nav > li > a:focus {
          background-color: #1e3f5a !important;
          color: #ffffff !important;
        }
        /* BioGeoBEARS tabs styling - Orange color */
        .navbar-default .navbar-nav > li > a[data-value='BioGeoBEARS Matrix Preparation'],
        .navbar-default .navbar-nav > li > a[data-value='BioGeoBEARS Setup'],
        .navbar-default .navbar-nav > li > a[data-value='Analysis & Results'],
        .navbar-default .navbar-nav > li > a[data-value='Ancestral Ranges Viz'] {
          color: #ff6b35 !important;
          font-weight: 600 !important;
        }
        .navbar-default .navbar-nav > li > a[data-value='BioGeoBEARS Matrix Preparation']:hover,
        .navbar-default .navbar-nav > li > a[data-value='BioGeoBEARS Matrix Preparation']:focus,
        .navbar-default .navbar-nav > li > a[data-value='BioGeoBEARS Setup']:hover,
        .navbar-default .navbar-nav > li > a[data-value='BioGeoBEARS Setup']:focus,
        .navbar-default .navbar-nav > li > a[data-value='Analysis & Results']:hover,
        .navbar-default .navbar-nav > li > a[data-value='Analysis & Results']:focus,
        .navbar-default .navbar-nav > li > a[data-value='Ancestral Ranges Viz']:hover,
        .navbar-default .navbar-nav > li > a[data-value='Ancestral Ranges Viz']:focus {
          color: #ff8c42 !important;
          font-weight: 600 !important;
        }
        .step-title {
          font-size: 28px;
          font-weight: bold;
          color: #2c5aa0;
          margin-bottom: 15px;
        }
        .guidance-text {
          background-color: #e8f4f8;
          padding: 15px;
          border-left: 5px solid #2c5aa0;
          margin-bottom: 20px;
          font-size: 14px;
          border-radius: 4px;
        }
        h4 {
          font-size: 18px;
          font-weight: 600;
          color: #2c5aa0;
        }
        .upload-status-success {
          background-color: #d4edda;
          border: 1px solid #c3e6cb;
          color: #155724;
          padding: 12px 15px;
          border-radius: 4px;
          margin-top: 10px;
          font-weight: 500;
        }
        .upload-status-error {
          background-color: #f8d7da;
          border: 1px solid #f5c6cb;
          color: #721c24;
          padding: 12px 15px;
          border-radius: 4px;
          margin-top: 10px;
          font-weight: 500;
        }
        .upload-status-info {
          background-color: #d1ecf1;
          border: 1px solid #bee5eb;
          color: #0c5460;
          padding: 12px 15px;
          border-radius: 4px;
          margin-top: 10px;
          font-weight: 500;
        }
        .gbif-filter-box {
          background-color: #f9fbfd;
          border: 1px solid #d6e2ef;
          border-left: 4px solid #2c5aa0;
          border-radius: 4px;
          padding: 12px 15px;
          margin-bottom: 14px;
        }
        .gbif-filter-box h5 {
          margin-top: 0;
          margin-bottom: 4px;
          font-size: 15px;
          font-weight: 600;
          color: #2c5aa0;
        }
        .gbif-filter-desc {
          font-size: 12.5px;
          color: #555;
          margin-bottom: 10px;
        }
        .gbif-suboptions {
          margin-left: 20px;
          padding-left: 12px;
          border-left: 2px solid #cbd9e8;
          margin-bottom: 8px;
        }
        .viz-layer-bar {
          background-color: #f9fbfd;
          border: 1px solid #d6e2ef;
          border-left: 4px solid #2c5aa0;
          border-radius: 4px;
          padding: 10px 12px;
          margin-top: 10px;
          margin-bottom: 6px;
        }
        .viz-layer-chips {
          display: flex;
          flex-wrap: wrap;
          gap: 8px;
          margin-top: 8px;
        }
        .viz-layer-chip {
          display: inline-flex;
          align-items: center;
          gap: 5px;
          background-color: #ffffff;
          border: 1px solid #cbd9e8;
          border-radius: 4px;
          padding: 4px 8px;
          font-size: 12.5px;
        }
        .viz-layer-chip .btn {
          padding: 1px 6px;
          font-size: 11.5px;
        }
        .leaflet-control-layers-overlays {
          max-height: 460px;
          overflow-y: auto;
        }
      "))
    ),
    
    # Tab 1: Welcome
    tabPanel(
      "Welcome",
      icon = icon("home"),
      div(
        class = "container-fluid",
        style = "padding: 40px;",
        h1("BRA (BioRangeAnalyzer Shiny)"),
        h3("Tool for manipulating biogeographic data and Ancestral Range Estimation with BioGeoBEARS"),
        hr(),
        p("This application provides a user-friendly interface for:"),
        tags$ul(
          tags$li("Loading occurrence data and phylogenetic trees"),
          tags$li("Extrapolating species ranges using multiple methods"),
          tags$li("Visualizing distributions and ancestral ranges"),
          tags$li("Running BioGeoBEARS analyses"),
          tags$li("Exporting results in multiple formats (NEXUS, TNT, NDM)")
        ),
        hr(),
        h3("Getting Started"),
        p("Follow these steps:"),
        tags$ol(
          tags$li("Go to 'Data Input' and upload your occurrence data (CSV/TXT) and phylogenetic tree"),
          tags$li("Go to 'Tree Validation' to check your tree properties"),
          tags$li("Go to 'Occurrence Statistics' to review sampling effort per species and the raw points on a map"),
          tags$li("Go to 'Range Extrapolation' to create species range maps"),
          tags$li("Go to 'Visualizations' to view your results"),
          tags$li("Go to 'Export Files' to download your results"),
          tags$li("Go to 'BioGeoBEARS Setup' to configure your analysis"),
          tags$li("Go to 'Analysis & Results' to run the analysis")
        )
      )
    ),
    
    # Tab 2: Data Input
    tabPanel(
      "Data Input",
      icon = icon("upload"),
      div(
        class = "container-fluid",
        style = "padding: 20px;",
        div(
          class = "step-title",
          "Step 1: Data Input"
        ),
        div(
          class = "guidance-text",
          p("Upload your occurrence data (CSV/TXT) and study area shapefile (required). Phylogenetic tree is optional.")
        ),
        div(
          class = "row",
          div(
            class = "col-md-6",
            radioButtons("occurrence_source", "Occurrence data source:",
                         choices = c("CSV/TXT with spp, long, lat" = "csv",
                                     "GBIF Darwin Core file (.zip, .csv, .txt)" = "gbif"),
                         selected = "csv", inline = TRUE),
            conditionalPanel(
              condition = "input.occurrence_source == 'csv'",
            h4("Occurrence Data", tags$span("(Required)", style = "color: red; font-weight: bold;")),
            div(
              class = "guidance-text",
              p(strong("Required CSV/TXT Format:")),
              p("Your CSV/TXT file MUST have exactly 3 columns (in any order):")
            ),
            tags$ul(
              tags$li(strong("spp"), " - Species name (e.g., 'Homo_sapiens')"),
              tags$li(strong("long"), " - Longitude in decimal degrees (e.g., -50.5)"),
              tags$li(strong("lat"), " - Latitude in decimal degrees (e.g., -25.3)")
            ),
            p("Example CSV/TXT content:"),
            pre("spp,long,lat\nSpecies1,-50.5,-25.3\nSpecies1,-51.2,-26.1\nSpecies2,-48.3,-24.5"),
            fileInput("occurrence_file", "Choose CSV/TXT file:", accept = c("text/csv", "text/plain", ".csv", ".txt")),
            actionButton("load_occurrence", "Load Data", class = "btn btn-primary"),
            br(), br(),
            htmlOutput("data_status")
            ),
            conditionalPanel(
              condition = "input.occurrence_source == 'gbif'",
              h4("GBIF / Darwin Core Data", tags$span("(Optional cleaning)", style = "color: green; font-weight: bold;")),
              div(
                class = "guidance-text",
                p("Upload a GBIF download (.zip with occurrence.txt) or a Darwin Core CSV/TXT/TSV file."),
                p("Needs the columns 'species', 'decimalLongitude' and 'decimalLatitude'. Every step below is optional."),
                p(em("Name checks need internet (GBIF backbone). The first CoordinateCleaner run downloads Natural Earth data."))
              ),
              fileInput("gbif_file", "Choose GBIF file:", accept = c(".zip", ".csv", ".txt", ".tsv")),
              actionButton("gbif_read", "Read file", class = "btn btn-primary"),
              br(), br(),
              htmlOutput("gbif_file_info"),
              hr(),
              div(
                class = "gbif-filter-box",
                h5("A. Taxonomic Name Cleaning"),
                p(class = "gbif-filter-desc", "Filter taxonomic ranks and standardise or validate cited taxon names."),
                checkboxInput("gbif_filter_rank", "Keep only records identified at selected taxonomic ranks", TRUE),
                conditionalPanel(
                  condition = "input.gbif_filter_rank",
                  div(
                    class = "gbif-suboptions",
                    uiOutput("gbif_rank_choices_ui"),
                    checkboxInput("gbif_rank_keep_na", "Keep records with missing taxonRank", TRUE)
                  )
                ),
                checkboxInput("gbif_name_case", "Format taxon names in sentence case (lower case except the first letter)", TRUE),
                checkboxInput("gbif_remove_irregular", "Remove records with irregular names (non-alphabetic characters, wrong number of words)", TRUE),
                checkboxInput("gbif_check_backbone", "Validate names against the GBIF backbone (needs internet)", TRUE),
                conditionalPanel(
                  condition = "input.gbif_check_backbone",
                  div(
                    class = "gbif-suboptions",
                    checkboxInput("gbif_replace_synonyms", "Replace synonyms by the accepted name", FALSE),
                    checkboxInput("gbif_remove_unmatched", "Remove records whose name is not found in the GBIF backbone", FALSE)
                  )
                ),
                checkboxInput("gbif_check_spelling", "Flag possible spelling discrepancies (edit distance within the same genus)", TRUE),
                conditionalPanel(
                  condition = "input.gbif_check_spelling",
                  div(
                    class = "gbif-suboptions",
                    checkboxInput("gbif_apply_spelling", "Apply spelling suggestions automatically", FALSE),
                    numericInput("gbif_max_dist", "Maximum edit distance", 2, min = 1, max = 5, step = 1)
                  )
                )
              ),
              div(
                class = "gbif-filter-box",
                h5("B. Geographic Coordinate & Record Cleaning"),
                p(class = "gbif-filter-desc", "Remove missing or suspicious coordinates, configure marine filtering, and filter by record source or year."),
                checkboxInput("gbif_remove_no_coords", "Remove records without coordinates", TRUE),
                checkboxInput("gbif_marine", "Marine species (keep ocean records; exclude continents and islands)", FALSE),
                checkboxGroupInput("gbif_cc_tests", "CoordinateCleaner spatial tests:",
                                   choices = c("Equal longitude/latitude" = "equal", "Zeros" = "zeros",
                                               "Valid range" = "validity", "Sea/land" = "seas",
                                               "GBIF headquarters" = "gbif", "Biodiversity institutions" = "institutions",
                                               "Capitals" = "capitals", "Country centroids" = "centroids",
                                               "Outliers" = "outliers"),
                                   selected = c("equal", "zeros", "validity", "seas")),
                tags$hr(style = "margin: 10px 0;"),
                tags$p(strong("Record provenance & collection year"), style = "margin-bottom: 6px; color: #2c5aa0; font-size: 13.5px;"),
                checkboxInput("gbif_filter_basis", "Remove records with unsuitable basisOfRecord", TRUE),
                conditionalPanel(
                  condition = "input.gbif_filter_basis",
                  div(
                    class = "gbif-suboptions",
                    uiOutput("gbif_basis_choices_ui"),
                    checkboxInput("gbif_keep_na_basis", "Keep records with missing basisOfRecord", TRUE)
                  )
                ),
                checkboxInput("gbif_filter_year", "Exclude records older than a given year", FALSE),
                conditionalPanel(
                  condition = "input.gbif_filter_year",
                  div(
                    class = "gbif-suboptions",
                    numericInput("gbif_min_year", "Keep records with year greater than", 1945, min = 1800, max = 2100, step = 1),
                    checkboxInput("gbif_year_keep_na", "Keep records with missing year", FALSE)
                  )
                )
              ),
              actionButton("gbif_apply", "Apply cleaning", class = "btn btn-warning"),
              br(), br(),
              htmlOutput("gbif_apply_status")
            )
          ),
          div(
            class = "col-md-6",
            h4("Phylogenetic Tree", tags$span("(Optional)", style = "color: green; font-weight: bold;")),
            p("Newick or Nexus format file"),
            fileInput("tree_file", "Choose tree file:", accept = c(".nwk", ".newick", ".nex", ".nexus", ".txt", ".tre")),
            actionButton("load_tree", "Load Tree", class = "btn btn-primary"),
            br(), br(),
            htmlOutput("tree_load_status")
          )
        ),
        conditionalPanel(
          condition = "input.occurrence_source == 'gbif'",
          div(
            class = "row",
            style = "margin-top: 20px;",
            div(
              class = "col-md-12",
              h4("Cleaning summary"),
              htmlOutput("gbif_summary"),
              DTOutput("gbif_log"),
              br(),
              leafletOutput("gbif_map", height = "500px"),
              br(),
              uiOutput("gbif_extra_cols_ui"),
              actionButton("gbif_use", "Use these data", class = "btn btn-success"),
              downloadButton("gbif_download_clean", "Download cleaned CSV"),
              br(), br(),
              htmlOutput("gbif_use_status"),
              h4("Names flagged (information only)"),
              h5("Irregular name format"),
              DTOutput("gbif_issues_irregular"),
              h5("Names not found in the GBIF backbone"),
              DTOutput("gbif_issues_invalid"),
              h5("Synonyms replaced"),
              DTOutput("gbif_synonyms"),
              h5("Spelling suggestions"),
              DTOutput("gbif_spelling")
            )
          )
        ),
        div(
          class = "row",
          style = "margin-top: 30px;",
          div(
            class = "col-md-12",
            h4("Study Area Shapefile", tags$span("(Required)", style = "color: red; font-weight: bold;")),
            div(
              class = "guidance-text",
              p(strong("Use this shapefile to:")),
              tags$ul(
                tags$li("Delimit where extrapolation runs"),
                tags$li("Filter occurrence points outside the study area"),
                tags$li("Create regular grid cells within the boundary")
              ),
              p("You can use a simple boundary polygon (e.g., Brazil outline only) to speed up analyses."),
              p(strong("IMPORTANT: Select ALL shapefile files at once!")),
              p("Your shapefile consists of multiple files. You MUST select all of them together:"),
              tags$ul(
                tags$li(strong(".shp"), " - Geometry (required)"),
                tags$li(strong(".shx"), " - Shape index (required)"),
                tags$li(strong(".dbf"), " - Attributes (required)"),
                tags$li(strong(".prj"), " - Projection (optional but recommended)")
              ),
              p("How to select multiple files: Hold Ctrl (or Cmd on Mac) and click each file, then click Open."),
              p("Example: Select America_Sul.shp, America_Sul.shx, America_Sul.dbf, America_Sul.prj all together.")
            ),
            fileInput("study_area_shapefile", "Choose ALL shapefile files together:", accept = c(".shp", ".dbf", ".shx", ".prj"), multiple = TRUE),
            actionButton("load_shapefile", "Load Shapefile", class = "btn btn-primary"),
            br(), br(),
            htmlOutput("shapefile_status")
          )
        )
      )
    ),
    
    # Tab 3: Tree Validation
    tabPanel(
      "Scanning Tree",
      icon = icon("sitemap"),
      div(
        class = "container-fluid",
        style = "padding: 20px;",
        div(
          class = "step-title",
          "Step 2: Scanning Tree"
        ),
        div(
          class = "guidance-text",
          p("Inspect your phylogenetic tree and check branch-length availability."),
          p("Important: for BioGeoBEARS analyses, use an ultrametric and time-calibrated (dated) tree.", style = "color: #8a6d3b; font-weight: 600;"),
          p("Tip: Use the checkbox to toggle node numbers. Zoom (mouse wheel), pan (drag), and hover to explore.", style = "font-size: 12px; color: #666;")
        ),
        div(
          class = "row",
          div(
            class = "col-md-12",
            h4("Tree Properties"),
            actionButton("validate_tree", "Inspect Tree", class = "btn btn-primary"),
            br(), br(),
            verbatimTextOutput("tree_validation_output")
          )
        ),
        br(),
        h4("Search Taxon in Tree"),
        p("Find a taxon and discover which clade (internal node) it belongs to:"),
        div(
          style = "display: flex; gap: 10px; margin-bottom: 15px;",
          selectizeInput("search_taxon", "Select taxon:", choices = NULL, multiple = FALSE, width = "300px"),
          actionButton("search_taxon_btn", "Find in Tree", class = "btn btn-info", style = "margin-top: 25px;")
        ),
        verbatimTextOutput("taxon_search_result"),
        br(),
        h4("Tree Visualization"),
        div(
          style = "margin-bottom: 10px;",
          checkboxInput("show_node_labels", "Show internal node numbers", value = TRUE),
          p("Tip: Uncheck to reduce visual clutter. Zoom with mouse wheel, pan with click+drag, hover to see node IDs.", style = "font-size: 11px; color: #666; margin-top: 5px;")
        ),
        ggiraph::girafeOutput("tree_plot", height = "650px"),
        br(),
        h4("Optional Clade Filter"),
        p("Optionally restrict downstream extrapolation to a single clade (all descendants of one internal node)."),
        checkboxInput("use_clade_filter", "Use a specific clade in next steps", value = FALSE),
        conditionalPanel(
          condition = "input.use_clade_filter == true",
          selectizeInput("clade_node_id", "Internal node ID:", choices = NULL, multiple = FALSE),
          verbatimTextOutput("clade_filter_status"),
          br(),
          h5("Clade Preview"),
          div(
            style = "margin-bottom: 10px;",
            checkboxInput("show_clade_node_labels", "Show internal node numbers", value = TRUE),
            p("Tip: Uncheck to reduce visual clutter. Zoom with mouse wheel, pan with click+drag, click node to see terminal taxa.", style = "font-size: 11px; color: #666; margin-top: 5px;")
          ),
          p("Interactive visualization of the selected clade:", style = "font-size: 11px; color: #666;"),
           ggiraph::girafeOutput("clade_tree_plot", height = "600px")
        )
      )
    ),
    
    # Tab 4: Occurrence Statistics (Step 3)
    tabPanel(
      "Occurrence Statistics",
      icon = icon("chart-bar"),
      div(
        class = "container-fluid",
        style = "padding: 20px;",
        div(
          class = "step-title",
          "Step 3: Occurrence Statistics"
        ),
        div(
          class = "guidance-text",
          p("Describe the occurrence dataset before any filtering or extrapolation: sampling effort per species, the species with the most records, and the raw points on a map."),
          p("This step is read-only: it does not change the data used in the following steps.", style = "font-size: 12px; color: #666;")
        ),
        div(
          class = "row",
          div(
            class = "col-md-4",
            radioButtons(
              "occ_stats_source",
              "Data to summarize:",
              choices = list(
                "Current dataset (after the Step 4 filters)" = "current",
                "Raw data (as loaded in Step 1)" = "raw"
              ),
              selected = "current"
            )
          ),
          div(
            class = "col-md-8",
            htmlOutput("occ_stats_status")
          )
        ),
        div(
          class = "row",
          div(
            class = "col-md-12",
            uiOutput("occ_stats_value_boxes")
          )
        ),
        br(),
        tabsetPanel(
          id = "occ_stats_tabs",
          tabPanel(
            "Records per Species",
            br(),
            fluidRow(
              column(
                4,
                sliderInput("occ_stats_top_n", "Species shown (top N):", min = 5, max = 60, value = 20, step = 5)
              ),
              column(
                4,
                checkboxInput("occ_stats_order_asc", "Sort ascending", value = FALSE)
              ),
              column(
                4,
                checkboxInput("occ_stats_label_bars", "Show counts on bars", value = TRUE)
              )
            ),
            plotly::plotlyOutput("occ_stats_bar_plot", height = "560px"),
            br(),
            h4("Records per species (full table)"),
            DT::dataTableOutput("occ_stats_table"),
            br(),
            downloadButton("download_occ_stats_table", "Download table (.csv)", class = "btn btn-success btn-sm")
          ),
          tabPanel(
            "Frequency Distribution",
            br(),
            fluidRow(
              column(
                4,
                numericInput("occ_stats_binwidth", "Histogram bin width (records):", value = 1, min = 1, step = 1)
              ),
              column(
                4,
                checkboxInput("occ_stats_log_x", "Log scale on x-axis", value = FALSE)
              ),
              column(
                4,
                p("Distribution of the number of records per species (all species, not only the top N).", style = "font-size: 12px; color: #666; margin-top: 30px;")
              )
            ),
            plotOutput("occ_stats_hist_plot", height = "520px"),
            br(),
            verbatimTextOutput("occ_stats_hist_summary")
          ),
          tabPanel(
            "Raw Points Map",
            br(),
            fluidRow(
              column(
                4,
                selectizeInput("occ_stats_map_species", "Species to display:", choices = NULL, multiple = TRUE, width = "100%")
              ),
              column(
                4,
                sliderInput("occ_stats_map_cex", "Point size:", min = 0.2, max = 3, value = 0.9, step = 0.1),
                checkboxInput("occ_stats_map_coast", "Draw world coastlines", value = TRUE)
              ),
              column(
                4,
                checkboxInput("occ_stats_map_outline", "Draw study area outline (from Step 1)", value = TRUE),
                checkboxInput("occ_stats_map_legend", "Show species legend (up to 25 species)", value = FALSE)
              )
            ),
            plotOutput("occ_stats_map_plot", height = "620px"),
            br(),
            htmlOutput("occ_stats_map_info")
          )
        )
      )
    ),
    
    # Tab 5: Data Preprocessing
    tabPanel(
      "Data Preprocessing",
      icon = icon("filter"),
      div(
        class = "container-fluid",
        style = "padding: 20px;",
        div(
          class = "step-title",
          "Step 4: Data Preprocessing"
        ),
        div(
          class = "guidance-text",
          p("Remove problematic taxa (singletons and degenerate cases) before extrapolation.")
        ),
        div(
          class = "row",
          div(
            class = "col-md-12",
            h4("Crop Study Area to Occurrence Extent"),
            div(
              class = "guidance-text",
              p("Clip the study area shapefile (for example the ecoregions or basins layer) to the region where the occurrence points actually are, so that the following steps only handle the polygons that can be used."),
              p("Keep a margin around the points: extrapolation methods (buffer, convex hull, MST) expand ranges beyond the records, so the margin must cover that expansion.", style = "color: #8a6d3b; font-weight: 600;"),
              p("Features are clipped to the crop window, so the study area boundary follows the original polygons inside the window and a straight edge at the window border.", style = "font-size: 12px; color: #666;")
            ),
            fluidRow(
              column(
                3,
                radioButtons(
                  "crop_points_source",
                  "Points to use:",
                  choices = list(
                    "Current dataset (after the Step 4 filters)" = "current",
                    "Raw data (as loaded in Step 1)" = "raw"
                  ),
                  selected = "current"
                )
              ),
              column(
                3,
                radioButtons(
                  "crop_method",
                  "Crop window:",
                  choices = list(
                    "Bounding box of points" = "bbox",
                    "Convex hull of points" = "hull"
                  ),
                  selected = "bbox"
                )
              ),
              column(
                3,
                numericInput("crop_pad_degrees", "Margin around points (degrees):", value = 2, min = 0, max = 20, step = 0.5)
              ),
              column(
                3,
                br(),
                actionButton("crop_study_area", "Crop and Use Shapefile", class = "btn btn-primary"),
                br(), br(),
                actionButton("restore_study_area", "Restore Original Shapefile", class = "btn btn-warning")
              )
            ),
            verbatimTextOutput("crop_summary"),
            plotOutput("crop_preview_plot", height = "420px"),
            br(),
            downloadButton("download_cropped_shapefile", "Download cropped shapefile (.zip)", class = "btn btn-success btn-sm"),
            br(), br(),
            uiOutput("crop_status")
          )
        ),
        br(),
        div(
          class = "row",
          div(
            class = "col-md-12",
            h4("Filter Points Outside Study Area"),
            p("If you loaded a study area shapefile in Step 1, you can remove occurrence points that fall outside the shapefile boundary."),
            actionButton("filter_points_by_shapefile", "Remove Points Outside Shapefile", class = "btn btn-success"),
            br(), br(),
            verbatimTextOutput("shapefile_filter_output")
          )
        ),
        br(),
        div(
          class = "row",
          div(
            class = "col-md-12",
            h4("Potentially Problematic Taxa Detection"),
            p("The following taxa may cause problems in range extrapolation:"),
            tags$ul(
              tags$li("Singletons: Taxa with only 1 occurrence point"),
              tags$li("Doubletons: Taxa with only 2 occurrence points (the convex hull degenerates into a line)"),
              tags$li("Degenerate: Taxa with 2 identical points (for convex hull)"),
              tags$li("Collinear: Taxa with all points on a line")
            ),
            actionButton("detect_problems", "Detect Problematic Taxa", class = "btn btn-info"),
            br(), br(),
            verbatimTextOutput("problem_detection_output")
          )
        ),
        br(),
        div(
          class = "row",
          div(
            class = "col-md-12",
            h4("Remove Problematic Taxa"),
            p("Choose what to remove, then apply the filter to the dataset (and tree tips, if provided):"),
            radioButtons(
              "problematic_removal_mode",
              "Removal strategy:",
              choices = list(
                "Remove singletons + doubletons" = "singletons_doubletons",
                "Remove only singletons" = "singletons_only",
                "Remove only doubletons" = "doubletons_only"
              ),
              selected = "singletons_doubletons"
            ),
            verbatimTextOutput("problematic_recommendation"),
            actionButton("remove_problems", "Remove Problematic Taxa", class = "btn btn-danger"),
            br(), br(),
            verbatimTextOutput("removal_output")
          )
        ),
        br(),
        div(
          class = "row",
          div(
            class = "col-md-12",
            h4("Harmonize Tree and Data"),
            p("Align taxa between occurrence data and tree without applying singleton/doubleton removal."),
            actionButton("harmonize_tree_data", "Harmonize Tree <-> Data", class = "btn btn-default"),
            br(), br(),
            verbatimTextOutput("harmonization_output")
          )
        ),
        br(),
        div(
          class = "row",
          div(
            class = "col-md-12",
            h4("Remove Duplicates"),
            p("Remove identical occurrence records within taxa (same spp, longitude and latitude):"),
            actionButton("remove_duplicates", "Remove Duplicates", class = "btn btn-warning"),
            br(), br(),
            verbatimTextOutput("duplicates_output")
          )
        ),
        br(),
        div(
          class = "row",
          div(
            class = "col-md-6",
            h4("Cleaned Data Summary"),
            verbatimTextOutput("cleaned_data_summary")
          ),
          div(
            class = "col-md-6",
            h4("Updated Tree"),
            plotOutput("updated_tree_plot", height = "300px"),
            br(),
            downloadButton("download_pruned_tree", "Download Pruned Tree", class = "btn btn-success btn-sm")
          )
        )
      )
    ),
    
    # Tab 4.5: Processed Tree
    tabPanel(
      "Processed Tree",
      icon = icon("sitemap"),
      div(
        class = "container-fluid",
        style = "padding: 20px;",
        div(
          class = "step-title",
          "Step 4b: Processed Tree"
        ),
        div(
          class = "guidance-text",
          p("View the phylogenetic tree after data preprocessing (taxa removal, harmonization)."),
          p("This tree is only available after tree harmonization in Step 4 (Data Preprocessing), which aligns the taxa in your occurrence data with the taxa in your phylogenetic tree.", style = "font-weight: bold; color: #2c5aa0;")
        ),
        br(),
        h4("Search Taxon in Processed Tree"),
        p("Find a taxon and discover which clade (internal node) it belongs to:"),
        div(
          style = "display: flex; gap: 10px; margin-bottom: 15px;",
          selectizeInput("search_taxon_processed", "Select taxon:", choices = NULL, multiple = FALSE, width = "300px"),
          actionButton("search_taxon_btn_processed", "Find in Tree", class = "btn btn-info", style = "margin-top: 25px;")
        ),
        verbatimTextOutput("taxon_search_result_processed"),
        br(),
        h4("Processed Tree Visualization"),
        div(
          style = "margin-bottom: 10px;",
          checkboxInput("show_node_labels_processed", "Show internal node numbers", value = TRUE),
          p("Tip: Uncheck to reduce visual clutter. Zoom with mouse wheel, pan with click+drag, hover to see node IDs.", style = "font-size: 11px; color: #666; margin-top: 5px;")
        ),
        ggiraph::girafeOutput("tree_plot_processed", height = "650px")
      )
    ),
    
    # Tab 5: Range Extrapolation
    tabPanel(
      "Range Extrapolation",
      icon = icon("map"),
      div(
        class = "container-fluid",
        style = "padding: 20px;",
        div(
          class = "step-title",
          "Step 5: Range Extrapolation"
        ),
        div(
          class = "guidance-text",
          p("Choose how occurrence points will be converted into ranges/areas for matrix and map outputs."),
          p("Occurrence points mode has two workflows: (1) regular grid cells (requires grid resolution) or (2) direct counting in user irregular polygons (no regular grid).", style = "font-size: 12px; color: #666;")
        ),
        uiOutput("extrap_method_info_ui"),
        div(
          style = "background-color: #e7f3ff; padding: 15px; border-radius: 4px; margin-bottom: 20px; border-left: 4px solid #2196F3;",
          h5("\U0001F4CC Important: Which methods work with PAE-PCE?"),
          p("PAE-PCE analysis (optional Step 6) requires a presence-absence matrix built from regular grid cells. Here's what works:", style = "font-weight: bold; margin-bottom: 10px;"),
          div(
            style = "margin-left: 15px; font-size: 13px;",
            p("\u2705 ", strong("Occurrence points for PAE-PCE and NDM"), " with ", tags$em("Regular grid only"), " workflow:"),
            p("Points \u2192 Assigned to regular grid cells \u2192 Matrix generated \u2192 Can use in PAE-PCE/NDM", style = "margin-left: 20px; color: #333;"),
            p("In PAE-PCE tab, select: ", tags$code("Occurrence points"), style = "margin-left: 20px; font-size: 11px; color: #555;"),
            br(),
            p("\u2705 ", strong("Occurrence points for PAE-PCE and NDM"), " with ", tags$em("Irregular polygons + regular grid"), " workflow:"),
            p("Points \u2192 Presence in irregular polygons \u2192 Converted to regular grid cells \u2192 Matrix generated \u2192 Can use in PAE-PCE/NDM", style = "margin-left: 20px; color: #333;"),
            p("In PAE-PCE tab, select: ", tags$code("Occurrence points"), style = "margin-left: 20px; font-size: 11px; color: #555;"),
            br(),
            p("\u2705 ", strong("MST, Buffer, Convex Hull"), ":"),
            p("Extrapolation generated \u2192 Converted to regular grid cells \u2192 Matrix generated \u2192 Can use in PAE-PCE/NDM", style = "margin-left: 20px; color: #333;"),
            p("In PAE-PCE tab, select the corresponding method (MST, Convex Hull, or Buffer)", style = "margin-left: 20px; font-size: 11px; color: #555;"),
            br(),
            p(tags$em("Note: All PAE-PCE/NDM analyses require a regular grid matrix. Select the desired method below and choose the grid resolution. The extrapolation and the Leaflet map in Visualizations will always show your results regardless."), style = "font-size: 12px; color: #555; margin-top: 5px;")
          )
        ),
        div(
          class = "row",
          div(
            class = "col-md-12",
            div(
              class = "guidance-text",
              p(strong("Note:"), " The study area shapefile should be loaded in Step 1 (Data Input). It will be used automatically for this extrapolation.")
            )
          )
        ),
        div(
          class = "row",
          div(
            class = "col-md-8",
            h4("Extrapolation Method"),
            selectInput(
              "extrap_method",
              "Select method:",
              choices = list(
                "Occurrence points for PAE-PCE and NDM analyses" = "occurrence_only",
                "Buffer (circular buffers)" = "buffer",
                "Convex Hull (minimum convex polygon)" = "convex_hull",
                "Minimum Spanning Tree" = "mst"
              ),
              selected = "buffer"
            ),
            conditionalPanel(
              condition = "input.extrap_method == 'buffer'",
              numericInput("buffer_width", "Buffer width (km):", value = 100, min = 1),
              checkboxInput("use_mean_dist", "Use mean distance between points", value = FALSE)
            ),
            conditionalPanel(
              condition = "input.extrap_method == 'occurrence_only'",
              div(
                class = "alert alert-info", style = "font-size: 12px; padding: 10px; margin-bottom: 10px;",
                p(strong("How this works:"), " Occurrence points will be assigned directly to regular grid cells to build the PAE-PCE/NDM matrix."),
                p("If you want to use range extrapolations (MST, Convex Hull, or Buffer) for PAE-PCE/NDM, ",
                  shiny::span(style = "font-weight: bold; color: #d9534f;", "go back and select the desired extrapolation method above, choose the grid resolution, and click Run Extrapolation."),
                  " The extrapolation will be converted to a regular grid matrix automatically."),
                p("The Leaflet map in Visualizations will always show your results regardless of the method chosen.")
              ),
              p("Choose one workflow below before running:"),
              radioButtons(
                "points_occurrence_mode",
                "Occurrence workflow:",
                choices = list(
                  "Regular grid only (points -> grid cells)" = "regular_grid",
                  "Irregular polygons + regular grid (points -> grid -> polygons)" = "irregular_with_grid"
                ),
                selected = "regular_grid"
              ),
              conditionalPanel(
                condition = "input.points_occurrence_mode == 'irregular_with_grid'",
                p(strong("Irregular polygons for counting/reporting units")),
                p("Examples: states, ecoregions, municipalities. Choose which column from your study area shapefile (loaded in Step 1) defines these units."),
                selectInput("points_irregular_bin_id_column", "Irregular polygon ID column (from study area shapefile):", choices = c("(No shapefile loaded)" = ""), selected = ""),
                p("Available columns are populated from the shapefile loaded in Step 1.", style = "font-size: 12px; color: #666;")
              ),
              conditionalPanel(
                condition = "input.points_occurrence_mode == 'regular_grid'",
                p("Regular grid workflow: occurrence points are assigned to grid cells based on the selected grid resolution.", style = "font-size: 12px; color: #666;")
              ),

              conditionalPanel(
                condition = "input.points_occurrence_mode == 'irregular_with_grid'",
                p("Grid-overlap workflow: points are first assigned to regular grid cells; then species counts per polygon are computed from grid-polygon overlap.", style = "font-size: 12px; color: #666;"),
                p("In this mode, richness by irregular polygons is computed automatically and the exported matrix basis becomes irregular polygons (derived from grid cells).", style = "font-size: 12px; color: #666;")
              )
            ),
            conditionalPanel(
              condition = "input.extrap_method == 'buffer' || input.extrap_method == 'convex_hull' || input.extrap_method == 'mst' || input.extrap_method == 'occurrence_only'",
              tags$hr(),
              h5("Richness by Irregular Polygons"),
              checkboxInput("enable_irregular_richness", "Compute richness by irregular polygons", value = FALSE),
              conditionalPanel(
                condition = "input.enable_irregular_richness == true",
                div(
                  class = "alert alert-warning", style = "font-size: 12px; padding: 10px; margin-bottom: 10px;",
                  p(strong("How richness is computed depends on the method selected above:")),
                  tags$ul(
                    tags$li(strong("MST:"), " The MST lines (minimum spanning tree) of each taxon are intersected with the irregular polygons. If an MST line crosses a polygon, that taxon is counted as present."),
                    tags$li(strong("Convex Hull:"), " The convex hull polygon of each taxon is intersected with the irregular polygons. If the hull overlaps a polygon, that taxon is counted as present."),
                    tags$li(strong("Buffer:"), " The buffer circle around each taxon's points is intersected with the irregular polygons. If the buffer overlaps a polygon, that taxon is counted as present."),
                    tags$li(strong("Occurrence points:"), " Only the occurrence points themselves are used. If a point falls inside a polygon, that taxon is counted as present in that polygon.")
                  ),
                  p("In all cases, richness = number of taxa present in each polygon. Results are shown in the Leaflet map (Visualizations tab).")
                ),
                p("Choose which column from your study area shapefile (loaded in Step 1) defines the subdivisions:"),
                selectInput("irregular_richness_id_column", "Subdivision ID column (from study area shapefile):", choices = c("(No shapefile loaded)" = ""), selected = ""),
                p("If left empty, the app will auto-detect a suitable ID column.", style = "font-size: 12px; color: #666;")
              )
            ),
            conditionalPanel(
              condition = "input.extrap_method == 'mst'",
              h5("MST Analysis Level"),
               radioButtons("mst_level", "Select level of analysis:",
                            choices = list(
                             "All Taxa (Individual MSTs)" = "all",
                             "Single MST for All Taxa" = "single_all",
                             "Specific Node(s) (Ancestral Area)" = "node",
                             "Specific Node(s) + Extra Taxa" = "node_taxa",
                             "Specific Taxa" = "taxa"
                            ),
                            selected = "all"),
               
                conditionalPanel(
                 condition = "input.mst_level == 'node' || input.mst_level == 'node_taxa'",
                  p("View the tree below to identify node numbers."),
                  p("Node mode builds an ancestral MST focused on selected internal node(s), instead of separate MST tracks for all taxa.", style = "font-size: 12px; color: #666;"),
                  p("Node numbers are shown as high-contrast labels (white text on red circles).", style = "font-size: 12px; color: #666;"),
                  selectizeInput("mst_node_ids", "Select Internal Node ID(s):", choices = NULL, multiple = TRUE),
                  plotOutput("mst_tree_plot", height = "520px")
                ),
               
               conditionalPanel(
                 condition = "input.mst_level == 'taxa' || input.mst_level == 'node_taxa'",
                 selectizeInput("mst_taxa_select", "Select Taxa:", choices = NULL, multiple = TRUE),
                 p("In 'node + extra taxa' mode, selected taxa are added to the taxa descending from selected node(s).", style = "font-size: 12px; color: #666;")
               )
             ),
            conditionalPanel(
              condition = "input.extrap_method != 'occurrence_only' || input.points_occurrence_mode == 'regular_grid' || input.points_occurrence_mode == 'irregular_with_grid'",
              numericInput("grid_resolution", "Grid resolution (degrees):", value = 1, min = 0.1, step = 0.1)
            ),
            conditionalPanel(
              condition = "input.extrap_method == 'occurrence_only'",
              p("If you only want to visualize occurrence points in Step 7, use the button below (no extrapolation, no matrix rebuild).", style = "font-size: 12px; color: #666;"),
              actionButton("plot_points_only", "Plot Points Only (No Extrapolation)", class = "btn btn-info"),
              tags$span(" ")
            ),
            actionButton("run_extrap", "Run Extrapolation", class = "btn btn-primary")
          ),
          div(
            class = "col-md-4",
            h4("Status"),
            verbatimTextOutput("extrap_status"),
            h5("Analysis Log"),
            verbatimTextOutput("extrap_console_log"),
            downloadButton("download_extrap_log", "Download Log (.txt)")
          )
        )
      )
    ),
    
    # Tab 5: PAE-PCE Analysis
    tabPanel(
      "PAE-PCE (Optional)",
      icon = icon("project-diagram"),
      div(
        class = "container-fluid",
        style = "padding: 20px;",
        div(
          class = "step-title",
          "Optional Analysis: PAE-PCE"
        ),
        div(
          class = "guidance-text",
          p("Run Parsimony Analysis of Endemicity with Parsimony Constraint (PAE-PCE) only if you want a post-MST generalized track analysis.")
        ),
        
        div(
          class = "row",
          div(
            class = "col-md-4",
            h4("Analysis Parameters"),
            p("Optional module. Select which extrapolation method's matrix to use for PAE-PCE analysis.", style = "color: #d9534f; font-weight: bold;"),
            
            # Method selector
            div(style = "background-color: #f5f5f5; padding: 10px; border-radius: 4px; margin-bottom: 15px;",
              h5("Select Extrapolation Method"),
              selectInput(
                "pae_method_choice",
                "Use presence-absence matrix from:",
                choices = c(
                  "Occurrence points \u2192 Regular grid" = "occurrence_only",
                  "Occurrence points \u2192 Irregular polygons \u2192 Regular grid" = "occurrence_irregular",
                  "Minimum Spanning Tree (MST) \u2192 Regular grid" = "mst",
                  "Convex Hull \u2192 Regular grid" = "mpc",
                  "Buffer \u2192 Regular grid" = "buffer",
                  "Custom data" = "custom"
                ),
                selected = "mst",
                width = "100%"
              ),
              p("Note: Only methods that have been run in Step 5 will be available.", style = "font-size: 11px; color: #666;")
            ),
            
            # Grid resolution info for occurrence_only
            div(style = "background-color: #d4edda; padding: 10px; border-radius: 4px; margin-bottom: 15px; border-left: 4px solid #28a745;",
              conditionalPanel(
                condition = "input.pae_method_choice == 'occurrence_only'",
                h5("\u2713 Grid Resolution (from Step 5)"),
                p("The grid resolution from your Step 5 extrapolation will be used automatically. No additional input needed.", style = "font-size: 12px; color: #155724;")
              ),
              conditionalPanel(
                condition = "input.pae_method_choice == 'occurrence_irregular'",
                h5("\u2713 Irregular Polygons + Grid (from Step 5)"),
                p("The irregular polygon assignment and grid resolution from your Step 5 extrapolation will be used automatically.", style = "font-size: 12px; color: #155724;")
              )
            ),
            
            # Option to use custom data
            div(style = "background-color: #f5f5f5; padding: 10px; border-radius: 4px; margin-bottom: 15px;",
              conditionalPanel(
                condition = "input.pae_method_choice == 'custom'",
                fileInput("pae_custom_matrix", "Upload presence-absence matrix (CSV/TXT):", accept = c(".csv", ".txt")),
                fileInput("pae_custom_shapefile", "Upload shapefile (.shp + .dbf + .shx):", multiple = TRUE, accept = c(".shp", ".dbf", ".shx")),
                numericInput("pae_custom_resol_x", "Grid resolution X:", value = 1, min = 0.1),
                numericInput("pae_custom_resol_y", "Grid resolution Y:", value = 1, min = 0.1),
                div(style = "background-color: #e8f4f8; padding: 8px; border-left: 3px solid #2c5aa0; margin-top: 8px; font-size: 11px;",
                  strong("Matrix format:"), br(),
                  "First column: grid IDs (numeric or text)", br(),
                  "Other columns: species names (0/1 for absence/presence)", br(),
                  "Example: grid_1,sp1,sp2,sp3", br(),
                  "         1,1,0,1", br(),
                  "         2,1,1,0"
                )
              )
            ),
            
             numericInput("pae_n_iterations", "Number of iterations (N):", value = 10, min = 1, max = 100),
             numericInput("pae_seed", "Random seed (reproducibility):", value = 123, min = 1),
             
              checkboxInput("pae_grid_view", "View grid on map", value = TRUE),
              checkboxInput("pae_label_grid", "Show grid numbers", value = TRUE),
              checkboxInput("pae_sobrepo", "Superimpose on existing MSTs", value = FALSE),
              p("PAE-PCE uses the MST presence-absence matrix (pres_abs.txt), with the same study-area shapefile and grid resolution from Step 5.", style = "font-size: 12px; color: #666;"),
            
            h5("Zoom / Extent (Optional)"),
            p("Leave empty to use full extent", style = "font-size: 12px; color: #666;"),
            fluidRow(
              column(6, numericInput("pae_xmin", "X Min:", value = NA)),
              column(6, numericInput("pae_xmax", "X Max:", value = NA))
            ),
            fluidRow(
              column(6, numericInput("pae_ymin", "Y Min:", value = NA)),
              column(6, numericInput("pae_ymax", "Y Max:", value = NA))
            ),
            
            actionButton("run_pae_pce", "Run PAE-PCE Analysis", class = "btn btn-primary", style = "width: 100%; margin-top: 15px;")
          ),
          div(
            class = "col-md-8",
            h4("Results"),
            tabsetPanel(
              tabPanel(
                "Generalized Track Map",
                br(),
                plotOutput("pae_pce_plot", height = "600px")
              ),
              tabPanel(
                "Species List",
                br(),
                DT::dataTableOutput("pae_pce_table"),
                br(),
                downloadButton("download_pae_table", "Download Table (.csv)", class = "btn btn-success")
              ),
              tabPanel(
                "Analysis Log",
                br(),
                downloadButton("download_pae_input_matrix", "Download exact PAE input matrix", class = "btn btn-info"),
                br(), br(),
                verbatimTextOutput("pae_input_matrix_info"),
                br(),
                verbatimTextOutput("pae_pce_log")
              )
            )
          )
        )
      )
    ),
    
    # Tab 6: Visualizations
    tabPanel(
      "Visualizations",
      icon = icon("image"),
      div(
        class = "container-fluid",
        style = "padding: 20px;",
        div(
          class = "step-title",
          "Step 7: Visualizations"
        ),
        div(
          class = "guidance-text",
          p("View maps of species distributions and richness by irregular polygons.")
        ),
        
        tabsetPanel(
            tabPanel(
              "Extrapolated Range Map",
            br(),
            div(
              class = "row",
              style = "margin-bottom: 15px;",
              div(
                class = "col-md-12",
                h4("Map Controls"),
                sliderInput(
                  "polygon_opacity",
                  "Polygon Opacity:",
                  min = 0,
                  max = 1,
                  value = 0.5,
                  step = 0.1
                ),
                checkboxInput("viz_overlay_all_methods", "Overlay layers from all extrapolation methods", value = FALSE),
                actionButton("load_polygons", "Reload output layers", class = "btn btn-default btn-sm"),
                actionButton("clear_visual_outputs", "Clear Output Layers", class = "btn btn-warning btn-sm"),
                br(),
                p("Colors are automatically assigned by species/layer and applied immediately after extrapolation.", style = "font-size: 12px; color: #666;"),
                p("Grid/raster files are still generated for outputs; map controls focus on shapefile/vector layers.", style = "font-size: 12px; color: #666;"),
                uiOutput("viz_layer_type_controls_ui")
              )
            ),
            uiOutput("distribution_map_panel")
            ),

            tabPanel(
              "Irregular Polygon Richness",
              br(),
              p("How to use this panel: In Step 1, load your study area shapefile. In Step 5, select Buffer/Convex Hull/MST or 'Occurrence points for PAE-PCE and NDM analyses', enable 'Compute richness by irregular polygons', choose the subdivision ID column from your shapefile, then click Run Extrapolation."),
              leaflet::leafletOutput("irregular_bins_map", height = "500px"),
              br(),
              fluidRow(
                column(12,
                  downloadButton("download_irregular_bins_table", "Download Table as CSV")
                )
              ),
              br(),
              DT::dataTableOutput("irregular_bins_table")
            )
        )
      )
    ),
    
    # Tab 6: Export Files
    tabPanel(
      "Export Files",
      icon = icon("download"),
      div(
        class = "container-fluid",
        style = "padding: 20px;",
        div(
          class = "step-title",
          "Step 8: Export Results"
        ),
        div(
          class = "guidance-text",
          p("Export your results in multiple formats."),
          p("For compatibility, area names are abbreviated (A, B, C, ...). Download the area-code mapping after export.", style = "font-size: 12px; color: #666;")
        ),

        radioButtons(
          "matrix_export_basis",
          "Matrix basis for exports:",
          choices = list(
            "Current matrix from last extrapolation" = "current",
            "Regular-grid matrix (when available)" = "regular",
            "Irregular-polygon matrix (when available)" = "irregular"
          ),
          selected = "current"
        ),
        verbatimTextOutput("matrix_export_status"),
        
        tabsetPanel(
          
          
          tabPanel(
            "TNT Matrix",
            br(),
            p("Export presence-absence matrix in TNT format."),
            p(tags$em("Saved as pres_abs.tnt, the name used by the 'TNT PAE-PCE Script'."), style = "font-size: 12px; color: #555;"),
            downloadButton("download_tnt_matrix", "Download TNT Matrix", class = "btn btn-success"),
            br(), br(),
            verbatimTextOutput("tnt_export_status")
          ),
          
          tabPanel(
            "NEXUS Export",
            br(),
            p("Export presence-absence matrix in NEXUS format."),
            selectInput(
              "nexus_method",
              "Select extrapolation method:",
              choices = list(
                "Occurrence Points (no extrapolation)" = "PTS",
                "Buffer" = "BUFF",
                "Convex Hull" = "MPC",
                "Minimum Spanning Tree" = "MST",
                "Irregular Bins" = "IRR_BINS"
              )
            ),
            downloadButton("download_nexus", "Download NEXUS File", class = "btn btn-success"),
            br(), br(),
            verbatimTextOutput("nexus_export_status")
          ),
          
          tabPanel(
            "TNT PAE-PCE Script",
            br(),
            p("Generate a script for TNT PAE-PCE analysis."),
            p(tags$em("The script loads out_TNT/pres_abs.tnt and writes its logs, trees and round outputs in out_TNT/. Create a folder named out_TNT, save the matrix downloaded from 'TNT Matrix' inside it as pres_abs.tnt, keep the script next to that folder and run TNT from there."), style = "font-size: 12px; color: #555;"),
            downloadButton("download_tnt_script", "Download TNT Script", class = "btn btn-success"),
            br(), br(),
            verbatimTextOutput("tnt_script_status")
          ),
          
          tabPanel(
            "NDM Export",
            br(),
            p("Export occurrence data in the NDM/VNDM .xyd format (VNDM-NDM syntax)."),
            div(style = "background:#f4f8fb; border-left:4px solid #337ab7; padding:8px 12px; margin-bottom:12px;",
              tags$b("Quick guide"),
              tags$ol(style = "margin-bottom:0; padding-left:18px;",
                tags$li(tags$b("Data source: "), "raw occurrence points, or the Step 5 extrapolated presence cells (one point per occupied cell, at its centroid). With extrapolated cells the cell size and origin are filled in from Step 5 automatically; you can still edit them."),
                tags$li(tags$b("Grid: "), "keep the VNDM default (10 x 10 cells), or set the origin and cell size (gridx / gridy), or the number of rows and columns. Only one of these options is used."),
                tags$li(tags$b("Fill / assume: "), "percentages of the cell size; leave at 0 to omit them (the practice example uses 5 5 and 25 25)."),
                tags$li(tags$b("Groups: "), "supra-specific taxa (typed, from a data column or from a species-name prefix) or clades of the loaded phylogeny. They are written after the data; at most N - 2 groups."),
                tags$li(tags$b("Map lines: "), "optional outline of the study area, drawn under the points."),
                tags$li("Click ", tags$b("Download NDM File"), " and read the status message below: it shows the number of species, records, groups and map lines, and any warning.")
              )
            ),
            h5("Data source"),
            radioButtons("ndm_data_source", NULL,
              choices = c(
                "Raw occurrence points" = "raw",
                "Extrapolated presence cells (Step 5 grid, one point per occupied cell)" = "extrapolated"
              ),
              selected = "raw"
            ),
            conditionalPanel(
              condition = "input.ndm_data_source == 'extrapolated'",
              uiOutput("ndm_extrap_info")
            ),
            h5("Grid definition"),
            radioButtons("ndm_grid_mode", NULL,
              choices = c(
                "VNDM default (10 x 10 cells)" = "default",
                "Custom origin and cell size (gridx / gridy)" = "origin",
                "Number of rows and columns" = "rows_cols"
              ),
              selected = "default"
            ),
            conditionalPanel(
              condition = "input.ndm_grid_mode == 'origin'",
              fluidRow(
                column(3, numericInput("ndm_grid_x0", "Grid origin - longitude (x)", value = 0, step = 0.1)),
                column(3, numericInput("ndm_grid_y0", "Grid origin - latitude (y, south edge)", value = 0, step = 0.1)),
                column(3, numericInput("ndm_cell_x", "Cell width (longitude, degrees)", value = 0.5, min = 1e-6, step = 0.1)),
                column(3, numericInput("ndm_cell_y", "Cell height (latitude, degrees)", value = 0.5, min = 1e-6, step = 0.1))
              ),
              p("Tip: the default origin is the lower-left corner of the data rounded down to a multiple of the cell size. Change it to align the grid with your study area. The latitude typed here is the south edge of the grid; the VNDM file stores the north edge (gridy), which the app computes for you.", style = "font-size: 11px; color: #666;")
            ),
            conditionalPanel(
              condition = "input.ndm_grid_mode == 'rows_cols'",
              fluidRow(
                column(3, numericInput("ndm_rows", "Rows", value = 10, min = 2, step = 1)),
                column(3, numericInput("ndm_cols", "Columns", value = 10, min = 2, step = 1))
              )
            ),
            h5("Fill / assume options (percent of cell size)"),
            fluidRow(
              column(3, numericInput("ndm_fill_x", "fill x", value = 0, min = 0, max = 100, step = 1)),
              column(3, numericInput("ndm_fill_y", "fill y", value = 0, min = 0, max = 100, step = 1)),
              column(3, numericInput("ndm_assume_x", "assume x", value = 0, min = 0, max = 100, step = 1)),
              column(3, numericInput("ndm_assume_y", "assume y", value = 0, min = 0, max = 100, step = 1))
            ),
            p("Leave at 0 to omit the 'fill' and 'assume' commands. Example used in the NDM practice: fill 5 5 and assume 25 25.", style = "font-size: 11px; color: #666;"),
            h5("Groups (supra-specific taxa / clades of the VNDM tree)"),
            selectInput("ndm_group_mode", "Define groups from:",
              choices = c(
                "None" = "none",
                "Supra-specific taxa from a data column" = "column",
                "Supra-specific taxa from species-name prefix" = "prefix",
                "Selected nodes of the loaded phylogeny" = "nodes",
                "All nodes of the loaded phylogeny (except the root)" = "all_nodes",
                "Supra-specific groups (one group per line)" = "custom"
              ),
              selected = "none"
            ),
            conditionalPanel(
              condition = "input.ndm_group_mode == 'custom'",
              textAreaInput("ndm_group_text", "Supra-specific groups (name: species 1, species 2, ...; one group per line)",
                rows = 5, resize = "vertical",
                placeholder = "alpha: Genus speciesA, Genus speciesB, Genus speciesC\nbeta: Genus speciesD, Genus speciesE"
              ),
              p("Species names must match those in the data (spaces are accepted; underscores are written to the file). A species can belong to more than one group.", style = "font-size: 11px; color: #666;")
            ),
            conditionalPanel(
              condition = "input.ndm_group_mode == 'column'",
              uiOutput("ndm_group_column_ui")
            ),
            conditionalPanel(
              condition = "input.ndm_group_mode == 'prefix'",
              textInput("ndm_group_sep", "Separator before the epithet (e.g. _ or space)", value = "_")
            ),
            conditionalPanel(
              condition = "input.ndm_group_mode == 'nodes'",
              selectizeInput("ndm_group_nodes", "Internal node IDs (select one or more):", choices = NULL, multiple = TRUE)
            ),
            checkboxInput("ndm_include_map", "Include the study area outline as VNDM map lines", value = FALSE),
            conditionalPanel(
              condition = "input.ndm_include_map == true",
              numericInput("ndm_map_tol", "Simplification tolerance (degrees)", value = 0.01, min = 0, step = 0.01)
            ),
            downloadButton("download_ndm", "Download NDM File", class = "btn btn-success"),
            br(), br(),
            verbatimTextOutput("ndm_export_status")
          ),
          
          tabPanel(
            "Shapefiles",
            br(),
            p("Download generated shapefiles from extrapolation methods."),
            fluidRow(
              column(6,
                selectInput(
                  "shapefile_dir",
                  "Select Output Directory:",
                  choices = list(
                    "Buffer (out_buffers)" = "out_buffers",
                    "Convex Hull (out_MCP)" = "out_MCP",
                    "Minimum Spanning Tree (out_MST)" = "out_MST",
                    "Regular Grid (out_grid)" = "out_grid",
                    "Irregular Bins (out_irregular_bins)" = "out_irregular_bins"
                  )
                ),
                actionButton("refresh_shapefiles", "Refresh File List", icon = icon("sync"))
              ),
              column(6,
                uiOutput("shapefile_download_ui")
              )
            )
          )
        )
      )
    ),
    
    # Tab 6: BioGeoBEARS Matrix Preparation
    tabPanel(
      "BioGeoBEARS Matrix Preparation",
      icon = icon("table"),
      
      div(
        class = "container-fluid",
        style = "padding: 20px;",
        div(
          class = "step-title",
          "Step 9: BioGeoBEARS Matrix Preparation"
        ),
        div(
          class = "guidance-text",
          p("Generate a presence/absence matrix for BioGeoBEARS from your occurrence data and shapefile."),
          p("The shapefile loaded in Step 1 will be used as the geographic areas. Choose an extrapolation method to determine species presence in each area.")
        ),
        
        # --- Shapefile Status ---
        h4("Shapefile Status"),
        div(
          style = "margin-bottom: 15px;",
          htmlOutput("bgb_shapefile_status_from_step1")
        ),
        
        hr(),
        
        # --- Configuration ---
        conditionalPanel(
          condition = "output.bgb_shapefile_loaded == true",
          
          h4("Matrix Generation Settings"),
          
          fluidRow(
            column(4,
              selectInput(
                "bgb_polygon_id_column",
                "Polygon ID column (from shapefile):",
                choices = c("(Auto-detect)" = ""),
                selected = ""
              )
            ),
            column(4,
              radioButtons(
                "bgb_extrap_method",
                "Extrapolation method:",
                choices = c(
                  "MST (Minimum Spanning Tree)" = "mst",
                  "Convex Hull" = "convexhull",
                  "Buffer" = "buffer"
                ),
                selected = "mst"
              )
            ),
            column(4,
              conditionalPanel(
                condition = "input.bgb_extrap_method == 'buffer'",
                numericInput(
                  "bgb_buffer_width",
                  "Buffer width (km):",
                  value = 100,
                  min = 1,
                  max = 5000,
                  step = 10
                )
              )
            )
          ),
          
          br(),
          actionButton("generate_bgb_matrix", "Generate BioGeoBEARS Matrix",
                       class = "btn btn-primary btn-lg",
                       icon = icon("cogs")),
          br(), br(),
          
          hr(),
          
          # --- Results ---
          h4("Matrix Status"),
          div(
            style = "border: 1px solid #ddd; background-color: #f9f9f9; padding: 15px; border-radius: 4px; margin-bottom: 15px;",
            verbatimTextOutput("bgb_matrix_status")
          ),
          
          # --- Matrix Preview ---
          conditionalPanel(
            condition = "output.bgb_matrix_generated == true",
            
            h4("Matrix Preview"),
            div(
              style = "border: 1px solid #ddd; background-color: #f9f9f9; padding: 15px; border-radius: 4px; margin-bottom: 15px; max-height: 300px; overflow-y: auto;",
              verbatimTextOutput("bgb_matrix_preview")
            ),
            
            h4("Area-Code Mapping"),
            div(
              style = "border: 1px solid #ddd; background-color: #f9f9f9; padding: 15px; border-radius: 4px; margin-bottom: 15px; max-height: 300px; overflow-y: auto;",
              verbatimTextOutput("bgb_area_code_mapping_status")
            ),
            
            hr(),
            
            h4("Downloads"),
            fluidRow(
              column(4,
                downloadButton("download_bgb_matrix_data", "Download .data file", class = "btn btn-success")
              ),
              column(4,
                downloadButton("download_bgb_matrix_csv", "Download .csv file", class = "btn btn-info")
              ),
              column(4,
                downloadButton("download_bgb_area_code_mapping", "Download area-code mapping", class = "btn btn-default")
              )
            ),
            br(),
            p("Ready to proceed to Step 10: BioGeoBEARS Setup", style = "font-size: 12px; color: #28a745; font-weight: bold;")
          )
        )
      )
    ),
    
    # Tab 7: BioGeoBEARS Setup
    tabPanel(
      "BioGeoBEARS Setup",
      icon = icon("cog"),
      
      div(
        class = "container-fluid",
        style = "padding: 20px;",
        div(
          class = "step-title",
          "Step 10: BioGeoBEARS Configuration"
        ),
        div(
          class = "guidance-text",
          p("Configure your BioGeoBEARS analysis."),
          p("You can use the matrix generated in this app (Step 5/8) or upload an external BioGeoBEARS .data file.", style = "font-size: 12px; color: #666;")
        ),

        div(
          class = "row",
          div(
            class = "col-md-6",
            h4("Geographic Matrix Source"),
            radioButtons(
              "bgb_geog_source",
              "Geographic data source:",
              choices = list(
                "Use matrix generated in this app" = "current",
                "Upload external BioGeoBEARS .data file" = "upload"
              ),
              selected = "current"
            ),
            conditionalPanel(
              condition = "input.bgb_geog_source == 'upload'",
              fileInput("bgb_geog_file", "Upload .data file:", accept = c(".data", ".txt"))
            )
          ),
          div(
            class = "col-md-6",
            h4("Tree Source"),
            radioButtons(
              "bgb_tree_source",
              "Tree source:",
              choices = list(
                "Use tree loaded in Step 1" = "step1",
                "Upload external Newick tree" = "upload"
              ),
              selected = "step1"
            ),
            conditionalPanel(
              condition = "input.bgb_tree_source == 'upload'",
              fileInput("bgb_tree_file", "Upload Newick tree:", accept = c(".tre", ".tree", ".newick", ".nwk", ".txt"))
            )
          )
        ),

        div(
          class = "row",
          div(
            class = "col-md-3",
            numericInput("bgb_max_range_size", "Max range size:", value = 3, min = 1, step = 1)
          ),
          div(
            class = "col-md-3",
            numericInput("bgb_min_branchlength", "Min branch length:", value = 0.000001, min = 0.000001, step = 0.000001)
          ),
          div(
            class = "col-md-3",
            numericInput("bgb_num_cores", "Number of cores:", value = 1, min = 1, step = 1)
          ),
          div(
            class = "col-md-3",
            selectInput("bgb_optimizer", "Optimizer:", choices = c("GenSA", "optimx"), selected = "GenSA")
          )
        ),
        checkboxInput("bgb_include_null_range", "Include null range", value = FALSE),
        verbatimTextOutput("bgb_input_status"),
        
        div(
          class = "row",
          div(
            class = "col-md-6",
            h4("Model Selection"),
            checkboxGroupInput(
              "bgb_models",
              "Select models to run:",
              choices = list(
                "DEC" = "DEC",
                "DEC+J" = "DECJ",
                "DIVALIKE" = "DIVALIKE",
                "DIVALIKE+J" = "DIVALIKEJ",
                "BAYAREALIKE" = "BAYAREALIKE",
                "BAYAREALIKE+J" = "BAYAREALIKEJ"
              ),
              selected = c("DEC", "DECJ")
            )
          ),
          div(
            class = "col-md-6",
            h4("Advanced Options"),
            checkboxInput("bgb_use_nested_starts", "Warm-start +J from nested model (d/e)", value = TRUE),
            checkboxInput("bgb_use_nested_starts_xwn", "Also warm-start x/w/n from nested model", value = FALSE),
            checkboxInput("use_distance_matrix", "Use distance matrix (x parameter)", value = FALSE),
            checkboxInput("use_dispersal_multiplier", "Use dispersal multiplier", value = FALSE),
            checkboxInput("use_time_slices", "Use time slices", value = FALSE)
          )
        ),
        
        hr(),
        
        h4("Upload Custom Matrices"),
        div(
          class = "guidance-text",
          p("Upload custom matrices for BioGeoBEARS analysis. Format: CSV or TXT with row and column names.")
        ),
        
        # Row 1: Distance and Dispersal Multipliers
        div(
          class = "row",
          div(
            class = "col-md-6",
            h5("Distance Matrix"),
            p("Pairwise distances between areas (for x parameter). Can include multiple time periods.", 
              style = "font-size: 12px; color: #666;"),
            fileInput(
              "distance_matrix_file",
              "Upload Distance Matrix (CSV/TXT):",
              accept = c(".csv", ".txt")
            ),
            actionButton("load_distance_matrix", "Load Matrix", class = "btn btn-sm btn-info"),
            br(),
            verbatimTextOutput("distance_matrix_status")
          ),
          div(
            class = "col-md-6",
            h5("Dispersal Multipliers"),
            p("Matrix of 0s and 1s restricting dispersal routes between areas (1=allowed, 0=blocked).", 
              style = "font-size: 12px; color: #666;"),
            fileInput(
              "dispersal_multipliers_file",
              "Upload Dispersal Multipliers (CSV/TXT):",
              accept = c(".csv", ".txt")
            ),
            actionButton("load_dispersal_multipliers", "Load Matrix", class = "btn btn-sm btn-info"),
            br(),
            verbatimTextOutput("dispersal_multipliers_status")
          )
        ),
        
        # Row 2: Environmental Distance and Areas-Allowed
        div(
          class = "row",
          div(
            class = "col-md-6",
            h5("Environmental Distance Matrix"),
            p("Environmental distances between areas (for n parameter). Same format as distance matrix.", 
              style = "font-size: 12px; color: #666;"),
            fileInput(
              "env_distance_matrix_file",
              "Upload Environmental Distance Matrix (CSV/TXT):",
              accept = c(".csv", ".txt")
            ),
            actionButton("load_env_distance_matrix", "Load Matrix", class = "btn btn-sm btn-info"),
            br(),
            verbatimTextOutput("env_distance_matrix_status")
          ),
          div(
            class = "col-md-6",
            h5("Areas-Allowed Matrix"),
            p("Defines which areas are available at each time period (1=available, 0=not available).", 
              style = "font-size: 12px; color: #666;"),
            fileInput(
              "areas_allowed_file",
              "Upload Areas-Allowed Matrix (CSV/TXT):",
              accept = c(".csv", ".txt")
            ),
            actionButton("load_areas_allowed", "Load Matrix", class = "btn btn-sm btn-info"),
            br(),
            verbatimTextOutput("areas_allowed_status")
          )
        ),
        
        # Row 3: Areas-Adjacency and Time Periods
        div(
          class = "row",
          div(
            class = "col-md-6",
            h5("Areas-Adjacency Matrix"),
            p("Defines which areas can coexist in species ranges (1=adjacent, 0=not adjacent).", 
              style = "font-size: 12px; color: #666;"),
            fileInput(
              "areas_adjacency_file",
              "Upload Areas-Adjacency Matrix (CSV/TXT):",
              accept = c(".csv", ".txt")
            ),
            actionButton("load_areas_adjacency", "Load Matrix", class = "btn btn-sm btn-info"),
            br(),
            verbatimTextOutput("areas_adjacency_status")
          ),
          div(
            class = "col-md-6",
            h5("Time Periods"),
            p("Vector of time periods in millions of years (Ma). One value per line.", 
              style = "font-size: 12px; color: #666;"),
            fileInput(
              "time_periods_file",
              "Upload Time Periods (TXT):",
              accept = c(".txt")
            ),
            actionButton("load_time_periods", "Load Periods", class = "btn btn-sm btn-info"),
            br(),
            verbatimTextOutput("time_periods_status")
          )
        ),
        
        # Summary
        div(
          class = "row",
          div(
            class = "col-md-12",
            h5("Loaded Matrices Summary"),
            verbatimTextOutput("matrices_summary"),
            br(),
            h5("Time-Stratified Validator"),
            verbatimTextOutput("bgb_strat_validation")
          )
        ),
        
        hr(),
        
        h4("Configuration Summary"),
        div(
          style = "border: 1px solid #ddd; background-color: #f9f9f9; padding: 15px; border-radius: 4px; margin-bottom: 15px; max-height: 400px; overflow-y: auto;",
          verbatimTextOutput("bgb_configuration_summary")
        ),
        downloadButton("download_bgb_configuration", "Download Configuration", class = "btn btn-default"),
        br(), br()
      )
    ),
    
    # Tab 8: Analysis & Results
    tabPanel(
      "Analysis & Results",
      icon = icon("bar-chart"),
      
      div(
        class = "container-fluid",
        style = "padding: 20px;",
        div(
          class = "step-title",
          "Step 11: Analysis & Results"
        ),
        div(
          class = "guidance-text",
          p("Run BioGeoBEARS analysis and view results.")
        ),
        
        actionButton("run_analysis", "Run BioGeoBEARS Analysis", class = "btn btn-primary btn-lg"),
        br(), br(),
        verbatimTextOutput("analysis_status"),
        br(),
        
        tabsetPanel(
          tabPanel(
            "Model Comparison",
            br(),
            h4("Model Comparison"),
            DT::dataTableOutput("model_comparison_table"),
            br(),
            downloadButton("download_model_comparison", "Download Model Comparison (.csv)", class = "btn btn-success"),
            br(), br(),
            downloadButton("download_bgb_models_rdata", "Download Fitted Models (.RData)", class = "btn btn-primary"),
            br(), br(),
            downloadButton("download_bgb_run_report", "Download Run Config Report (.txt)", class = "btn btn-info"),
            br(), br(),
            p("Tip: use this file as the model-selection report for reproducibility.", style = "font-size: 12px; color: #666;")
          ),
          
          tabPanel(
            "Likelihood Ratio Test",
            br(),
            h4("Likelihood Ratio Test (LRT)"),
            div(
              class = "row",
              div(
                class = "col-md-6",
                selectInput("lrt_model1", "Model 1:", choices = c("DEC", "DECJ")),
                selectInput("lrt_model2", "Model 2:", choices = c("DEC", "DECJ"))
              ),
              div(
                class = "col-md-6",
                actionButton("run_lrt", "Run LRT", class = "btn btn-primary")
              )
            ),
            br(),
            verbatimTextOutput("lrt_results")
          )
        )
      )
    ),
    
    # Tab 8: Visualizations - Ancestral Ranges
    tabPanel(
      "Ancestral Ranges Viz",
      icon = icon("sitemap"),
      
      div(
        class = "container-fluid",
        style = "padding: 20px;",
        div(
          class = "step-title",
          "Step 12: Visualizations - Ancestral Ranges"
        ),
        div(
          class = "guidance-text",
          p("View ancestral ranges and range uncertainty from BioGeoBEARS analysis."),
          p("After running BioGeoBEARS (Step 11), choose a fitted model below to visualize ancestral states.", style = "font-size: 12px; color: #666;")
        ),
        selectInput("bgb_visual_model_ancestral", "BioGeoBEARS model for visualization:", choices = c("(Run BioGeoBEARS first)" = ""), selected = ""),
        downloadButton("download_bgb_ancestral_pdf_step8", "Download ancestral ranges + uncertainty (PDF)", class = "btn btn-success btn-sm"),
        br(), br(),
        
        tabsetPanel(
          tabPanel(
            "Ancestral Ranges",
            br(),
            h4("Ancestral Ranges"),
            p("Most likely ancestral ranges at each node (text labels)."),
            fluidRow(
              column(4,
                sliderInput(
                  "ancestral_ranges_label_offset_step8",
                  "Terminal label offset:",
                  min = 0, max = 1, value = 0.35, step = 0.05
                )
              ),
              column(4,
                sliderInput(
                  "ancestral_ranges_tip_cex_app_step8",
                  "Terminal label size:",
                  min = 0.3, max = 2, value = 0.95, step = 0.05
                )
              ),
              column(4,
                sliderInput(
                  "ancestral_ranges_state_cex_app_step8",
                  "Node range-box size:",
                  min = 0.3, max = 2, value = 1.0, step = 0.05
                )
              )
            ),
            plotOutput("ancestral_ranges_plot_step8", height = "650px"),
            br(),
            verbatimTextOutput("ancestral_ranges_status_step8")
          ),
          
          tabPanel(
            "Range Uncertainty",
            br(),
            h4("Range Uncertainty"),
            p("Node-level uncertainty as pie charts of ancestral-range probabilities."),
            fluidRow(
              column(3,
                sliderInput(
                  "range_uncertainty_label_offset_step8",
                  "Terminal label offset:",
                  min = 0, max = 1, value = 0.2, step = 0.05
                )
              ),
              column(3,
                sliderInput(
                  "range_uncertainty_tip_cex_app_step8",
                  "Terminal label size:",
                  min = 0.3, max = 2, value = 0.95, step = 0.05
                )
              ),
              column(3,
                sliderInput(
                  "range_uncertainty_state_cex_app_step8",
                  "Pie size:",
                  min = 0.3, max = 2, value = 1.0, step = 0.05
                )
              )
            ),
            plotOutput("range_uncertainty_plot_step8", height = "650px"),
            br(),
            verbatimTextOutput("range_uncertainty_status_step8")
          )
        )
      )
    ),
    
    # Tab 9: About
    tabPanel(
      "About",
      icon = icon("info-circle"),
      div(
        class = "container-fluid",
        style = "padding: 40px;",
        h2("About BRA (BioRangeAnalyzer Shiny)"),
        hr(),
        h3("Project"),
        p("BRA project page:"),
        p(tags$a(href = "https://jozecaricardo.github.io/biogeografiaAULAS/", "https://jozecaricardo.github.io/biogeografiaAULAS/", target = "_blank")),
        hr(),
        h3("Authors"),
        tags$ul(
          tags$li("José Ricardo Inacio Ribeiro (Universidade Federal do Pampa (UNIPAMPA), campus São Gabriel, Rio Grande do Sul State, Brazil)"),
          tags$li("Augusto Ferrari (Universidade Federal do Rio Grande (FURG), Rio Grande State, Brazil)")
        ),
        hr(),
        h3("Features"),
        tags$ul(
          tags$li("Range extrapolation (buffers, convex hulls, MST)"),
          tags$li("Phylogenetic tree plotting"),
          tags$li("Comprehensive model comparison"),
          tags$li("Statistical tests (AIC, AICc, LRT)"),
          tags$li("Export to multiple formats")
        ),
        hr(),
        h3("Citation"),
        p("If you use this application, please cite:"),
        code("BRA (BioRangeAnalyzer Shiny) (2025)"),
        hr(),
        h3("References"),
        tags$ul(
          tags$li("Matzke, N.J. (2013). BioGeoBEARS: BioGeography with Bayesian and Likelihood Evolutionary Analysis in R Scripts.")
        )
      )
    )
  )
)
