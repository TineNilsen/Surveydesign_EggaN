library(shiny)
library(here)
library(pracma)

# Source all pipeline functions from the main R/ directory
source(here("R", "geo_to_cartesian.R"))
source(here("R", "cartesian_to_geo.R"))
source(here("R", "survey_parameters.R"))
source(here("R", "sample_trawl_stations.R"))
source(here("R", "zigzag_one_band.R"))
source(here("R", "zigzag_all_bands.R"))
source(here("R", "assign_substrata.R"))
source(here("R", "permutations.R"))
source(here("R", "travelling_salesman.R"))
source(here("R", "optimise_route.R"))
source(here("R", "insert_outlier_detours.R"))
source(here("R", "zigzag_bjornoya.R"))
source(here("R", "build_route_table.R"))
source(here("R", "export_substrata_csv.R"))
source(here("R", "export_substrata_csv_alt.R"))
source(here("shiny", "pipeline_app.R"))

# Default parameter values (match survey_parameters.R defaults)
defaults <- list(
  hauls_per_stratum = "3,10,10,3,3,10,10,3,3,13,11,3,3,6,6,0",
  dsnm              = "30,30,30,30",
  dypmax            = "1200,1500,1200,1200",
  smode             = "2,1,2,2",
  vel               = 10,
  dyext             = 0.035,
  ntrawlbj          = 10,
  tidbjrenna        = 40,
  seed              = 1
)

ui <- fluidPage(
  titlePanel("EggaNord Survey Route Generator"),

  sidebarLayout(
    sidebarPanel(
      width = 3,

      h5("Random seed"),
      numericInput("seed", NULL, value = defaults$seed, min = 1, step = 1),

      hr(),
      h5("Ship speed (knots)"),
      numericInput("vel", NULL, value = defaults$vel, min = 5, max = 25, step = 1),

      h5("Bjørnøyrenna trawl hauls"),
      numericInput("ntrawlbj", NULL, value = defaults$ntrawlbj, min = 1, max = 30, step = 1),

      h5("Bjørnøyrenna survey time (hours)"),
      numericInput("tidbjrenna", NULL, value = defaults$tidbjrenna, min = 10, max = 120, step = 1),

      hr(),
      h5("Hauls per stratum — 16 values, comma-separated"),
      p(style = "font-size:11px; color:grey;",
        "Strata ordered by latitude band (68–70.5, 70.5–73.5, 73.5–76, 76–80°N),",
        "each band split into depth zones (400–700, 700–1000, 1000–1500 m) × direction."),
      textInput("hauls_per_stratum", NULL, value = defaults$hauls_per_stratum),

      h5("Substratum spacing dsnm (nmi) — 4 values"),
      textInput("dsnm", NULL, value = defaults$dsnm),

      h5("Max depth dypmax (m) — 4 values"),
      textInput("dypmax", NULL, value = defaults$dypmax),

      h5("Headline mode smode — 4 values (1=straight, 2=curved)"),
      textInput("smode", NULL, value = defaults$smode),

      hr(),
      actionButton("run", "Generate route", class = "btn-primary btn-block"),
      br(),
      uiOutput("run_status")
    ),

    mainPanel(
      width = 9,
      tabsetPanel(
        tabPanel("Route table",
                 br(),
                 DT::dataTableOutput("route_table")),

        tabPanel("Zone times",
                 br(),
                 tableOutput("zone_times")),

        tabPanel("Summary",
                 br(),
                 verbatimTextOutput("summary"))
      )
    )
  )
)

server <- function(input, output, session) {

  # Parse a comma-separated string to a numeric vector
  parse_vec <- function(s, type = "numeric") {
    v <- trimws(strsplit(s, ",")[[1]])
    if (type == "integer") as.integer(v) else as.numeric(v)
  }

  result <- eventReactive(input$run, {
    hauls_per_stratum <- parse_vec(input$hauls_per_stratum, "integer")
    dsnm              <- parse_vec(input$dsnm)
    dypmax            <- parse_vec(input$dypmax)
    smode             <- parse_vec(input$smode, "integer")

    set.seed(input$seed)

    run_pipeline_app(
      hauls_per_stratum = hauls_per_stratum,
      dsnm              = dsnm,
      dypmax            = dypmax,
      smode             = smode,
      vel               = input$vel,
      dyext             = defaults$dyext,
      ntrawlbj          = input$ntrawlbj,
      tidbjrenna        = input$tidbjrenna
    )
  })

  output$run_status <- renderUI({
    req(result())
    r <- result()
    tags$p(style = "color:green; font-size:12px;",
           sprintf("Route generated — %d waypoints, %.0f nmi, %.1f days",
                   nrow(r$route_table),
                   max(r$route_table$distcum),
                   max(r$route_table$hrcum) / 24))
  })

  output$route_table <- DT::renderDataTable({
    req(result())
    DT::datatable(
      result()$route_table,
      options = list(pageLength = 25, scrollX = TRUE),
      rownames = FALSE
    )
  })

  output$zone_times <- renderTable({
    req(result())
    result()$zone_times
  }, striped = TRUE, hover = TRUE)

  output$summary <- renderPrint({
    req(result())
    r <- result()
    rt <- r$route_table
    cat(sprintf("Waypoints      : %d\n",   nrow(rt)))
    cat(sprintf("Total distance : %.1f nmi\n", max(rt$distcum)))
    cat(sprintf("Total time     : %.1f hr (%.2f days)\n",
                max(rt$hrcum), max(rt$hrcum) / 24))
    cat(sprintf("Egga trawls    : %d (%d inlier, %d outlier)\n",
                length(r$j2) + length(r$j3), length(r$j2), length(r$j3)))
    cat(sprintf("Bjørnøyrenna   : %d trawls\n", length(r$j4)))
    cat(sprintf("Lat range      : %.1f – %.1f°N\n", min(rt$lat), max(rt$lat)))
    cat(sprintf("Lon range      : %.1f – %.1f°E\n", min(rt$lon), max(rt$lon)))
  })
}

shinyApp(ui, server)
