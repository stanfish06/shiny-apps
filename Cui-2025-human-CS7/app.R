library(shiny)
library(bslib)
library(plotly)
library(Seurat)
library(htmlwidgets)
library(viridisLite)

CS7_human_embryo <- readRDS("./CS7_human_embryo.rds")
coords_aligned <- read.csv("aligned_coords.csv")

ui <- page_sidebar(
  title = "Cui-2025 CS7 human",
  sidebar = sidebar(
    sliderInput(
      inputId = "ps",
      label = "Point Size:",
      min = 1,
      max = 10,
      value = 5,
      step = 0.5
    ),
    wellPanel(
      sliderInput(
        inputId = "x",
        label = "X scale:",
        min = 0,
        max = 1,
        value = 1,
        step = 0.1
      ),
      sliderInput(
        inputId = "y",
        label = "Y scale:",
        min = 0,
        max = 1,
        value = 1,
        step = 0.1
      ),
      sliderInput(
        inputId = "z",
        label = "Z scale:",
        min = 0,
        max = 1,
        value = 1,
        step = 0.1
      )
    ),
    sliderInput("cmap_clip", "Color Range", min = 0, max = 1, step = 0.01, value = c(0, 1)),
    selectInput("gene", "Gene:", rownames(CS7_human_embryo))
  ),
  plotlyOutput(outputId = "plot")
)

server <- function(input, output) {
  meta <- CS7_human_embryo@meta.data
  meta$z <- as.integer(gsub("slice", "", meta$orig.ident))
  meta$x_aligned <- coords_aligned$x
  meta$y_aligned <- coords_aligned$y
  meta$z_aligned <- coords_aligned$z
  
  output$plot <- renderPlotly({
    # First panel: cell types
    p1 <- plot_ly(
      meta, 
      x = ~x_aligned, 
      y = ~y_aligned, 
      z = ~z_aligned, 
      color = ~clusters, 
      type = "scatter3d",
      mode = "markers",
      marker = list(size = input$ps, opacity = input$alpha),
      scene = "scene1"
    ) %>% layout(scene1 = list(aspectratio = list(x = input$x, y = input$y, z = input$z)), legend = list(itemsizing = "constant"))
    
    # Gene expression
    meta[[input$gene]] <- FetchData(CS7_human_embryo, input$gene)[, 1]
    min_exp <- min(meta[[input$gene]], na.rm = TRUE)
    max_exp <- max(meta[[input$gene]], na.rm = TRUE)
    lb <- input$cmap_clip[1] * (max_exp - min_exp) + min_exp
    ub <- input$cmap_clip[2] * (max_exp - min_exp) + min_exp
    
    # Clip and split
    meta[[input$gene]][ meta[[input$gene]] < lb ] <- 0
    meta[[input$gene]][ meta[[input$gene]] > ub ] <- ub
    meta_plot <- meta[meta[[input$gene]] > 0, ]
    meta_hide <- meta[meta[[input$gene]] == 0, ]
    
    # Panel 2 background: low expression gray points
    p2 <- plot_ly(
      meta_plot,
      x = ~x_aligned, 
      y = ~y_aligned, 
      z = ~z_aligned,
      type = "scatter3d",
      mode = "markers",
      color = as.formula(paste0("~`", input$gene, "`")),
      marker = list(
        size = input$ps,
        colorscale = "Viridis"
      ),
      scene = "scene2",
      name = "expression (positive cells)"
    ) %>% layout(scene2 = list(aspectratio = list(x = input$x, y = input$y, z = input$z)))
    
    # Panel 2 foreground: actual expression
    p2 <- add_trace(
      p2,
      data = meta_hide,
      x = ~x_aligned, 
      y = ~y_aligned, 
      z = meta_hide$z_aligned,
      type = "scatter3d",
      mode = "markers",
      marker = list(
        size = input$ps,
        color = "rgb(238,238,238)",
        opacity = 0.2
      ),
      scene = "scene2",
      inherit = FALSE,
      name = "expression (negative cells)",
      showlegend = FALSE
    )
    
    # Combine plots
    fig <- subplot(p1, p2, shareX = TRUE, shareY = TRUE) %>%
      layout(
        scene1 = list(domain = list(x = c(0, 0.5), y = c(0, 1))),
        scene2 = list(domain = list(x = c(0.5, 1), y = c(0, 1)))
      )
    
    # Sync camera views
    onRender(fig, "
      function(el, x) {
        var gd = document.getElementById(el.id);
        var isUnderRelayout = false;

        gd.on('plotly_relayout', function(eventdata) {
          if (eventdata['scene.camera']) {
            if (!isUnderRelayout) {
              isUnderRelayout = true;
              Plotly.relayout(gd, {'scene2.camera': eventdata['scene.camera']})
                .then(() => { isUnderRelayout = false; });
            }
          } else if (eventdata['scene2.camera']) {
            if (!isUnderRelayout) {
              isUnderRelayout = true;
              Plotly.relayout(gd, {'scene.camera': eventdata['scene2.camera']})
                .then(() => { isUnderRelayout = false; });
            }
          }
        });
      }
    ")
  })
}


shinyApp(ui = ui, server = server)