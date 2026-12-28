# Geometry of adaptive variance: a two-SNP, two-trait toy model
#
# Left:  a population as a point in allele-frequency space.
# Right: the same population in trait space, with its G ellipse.
#
# Model: G = 2 A' W A, W = diag(p(1 - p)); trait shift = 2 A' dp;
#        offset D2 = delta' G^-1 delta. Additive effects, no LD, constant A.
#
# Run with:  shiny::runApp("app.R")
# Requires:  install.packages("shiny")

library(shiny)

# ---- Model -----------------------------------------------------------------

# A has one row per SNP and one column per trait.
trait_mean <- function(p, A) drop(2 * crossprod(A, p))

g_matrix <- function(p, A) 2 * crossprod(A, p * (1 - p) * A)

# NULL when the two SNPs have parallel effects, so G cannot be inverted.
solve_shift <- function(p, A, delta) {
  if (abs(det(A)) < 1e-6) return(NULL)
  dp <- drop(solve(2 * t(A), delta))
  target <- p + dp
  list(
    dp = dp,
    target = target,
    D2 = drop(delta %*% solve(g_matrix(p, A), delta)),
    reachable = all(target >= -1e-9 & target <= 1 + 1e-9)
  )
}

ellipse_points <- function(center, G, n = 200) {
  e <- eigen(G, symmetric = TRUE)
  th <- seq(0, 2 * pi, length.out = n)
  xy <- e$vectors %*% (sqrt(pmax(e$values, 0)) * rbind(cos(th), sin(th)))
  t(xy + center)
}

# ---- Appearance ------------------------------------------------------------

col_pop <- "#534AB7"
col_shift <- "#D85A30"
col_line <- "#878787"
col_region <- "#EFEFEF"

defaults <- list(
  p1 = 0.30, p2 = 0.60, angle = 40, size = 0.60,
  a11 = 1.00, a12 = 0.35, a21 = 0.30, a22 = 0.90
)

# ---- Interface -------------------------------------------------------------

ui <- fluidPage(
  tags$head(tags$style(HTML("
    body { max-width: 1200px; margin: auto; padding-bottom: 32px; }
    .stat { display: inline-block; margin: 4px 32px 12px 0; }
    .stat b { display: block; font-size: 24px; font-weight: 500; }
    summary { display: list-item; cursor: pointer; }
    .ok { color: #3B6D11; } .no { color: #A32D2D; }
  "))),
  titlePanel("Geometry of adaptive variance"),
  p("A toy model with two SNPs and two traits. Click the left plot or use the",
    "sliders to move the population."),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("Population"),
      sliderInput("p1", "SNP 1 frequency", 0.01, 0.99, defaults$p1, 0.01, ticks = FALSE),
      sliderInput("p2", "SNP 2 frequency", 0.01, 0.99, defaults$p2, 0.01, ticks = FALSE),
      actionButton("mirror", "Mirror: p to 1 - p"),
      h4("Required trait shift"),
      sliderInput("angle", "Direction (degrees)", 0, 360, defaults$angle, 5, ticks = FALSE),
      sliderInput("size", "Size", 0.05, 1.5, defaults$size, 0.05, ticks = FALSE),
      tags$details(
        tags$summary("Allelic effects"),
        br(),
        sliderInput("a11", "SNP 1 on trait 1", -1, 1, defaults$a11, 0.05, ticks = FALSE),
        sliderInput("a12", "SNP 1 on trait 2", -1, 1, defaults$a12, 0.05, ticks = FALSE),
        sliderInput("a21", "SNP 2 on trait 1", -1, 1, defaults$a21, 0.05, ticks = FALSE),
        sliderInput("a22", "SNP 2 on trait 2", -1, 1, defaults$a22, 0.05, ticks = FALSE)
      ),
      br(),
      actionButton("reset", "Reset")
    ),
    mainPanel(
      width = 9,
      uiOutput("stats"),
      fluidRow(
        column(6, plotOutput("freq", height = "430px", click = "freq_click")),
        column(6, plotOutput("trait", height = "430px"))
      ),
      p(strong("Purple:"), "the population, with its G ellipse on the right.",
        strong("Orange:"), "the required shift, drawn in both spaces.",
        strong("Dashed:"), "equal total additive variance.",
        strong("Gray:"), "trait means reachable with these two SNPs."),
      h4("Things to try"),
      tags$ul(
        tags$li("Set both frequencies to 0.1, then press Mirror. Variance and",
                "offset stay the same, but the shift is no longer reachable."),
        tags$li("Hold the shift fixed and move the population. The offset",
                "changes although the target shift does not."),
        tags$li("Push one SNP toward 0 or 1. The ellipse collapses toward the",
                "other SNP's effect direction.")
      ),
      p(em("Assumes additive effects, no linkage disequilibrium, and the same",
           "effects in every population. With only two SNPs there is one way to",
           "make each shift; with more SNPs, others could compensate when one",
           "reaches fixation."))
    )
  )
)

# ---- Server ----------------------------------------------------------------

server <- function(input, output, session) {
  freqs <- reactive(c(input$p1, input$p2))
  effects <- reactive(matrix(
    c(input$a11, input$a12, input$a21, input$a22), 2, byrow = TRUE
  ))
  shift <- reactive({
    th <- input$angle * pi / 180
    input$size * c(cos(th), sin(th))
  })
  result <- reactive(solve_shift(freqs(), effects(), shift()))

  move_to <- function(p) {
    p <- round(pmin(pmax(p, 0.01), 0.99), 2)
    updateSliderInput(session, "p1", value = p[1])
    updateSliderInput(session, "p2", value = p[2])
  }

  observeEvent(input$freq_click,
               move_to(c(input$freq_click$x, input$freq_click$y)))
  observeEvent(input$mirror, move_to(1 - freqs()))
  observeEvent(input$reset, for (id in names(defaults)) {
    updateSliderInput(session, id, value = defaults[[id]])
  })

  output$stats <- renderUI({
    va <- sum(diag(g_matrix(freqs(), effects())))
    r <- result()
    stat <- function(label, value, class = "") {
      div(class = "stat", label, tags$b(class = class, value))
    }
    tagList(
      stat("Total additive variance", sprintf("%.2f", va)),
      if (is.null(r)) {
        stat("Offset D\u00b2", "Undefined: SNP effects are parallel", "no")
      } else {
        tagList(
          stat("Offset D\u00b2", sprintf("%.2f", r$D2)),
          stat("Required shift",
               if (r$reachable) "Reachable" else "Not reachable: passes 0 or 1",
               if (r$reachable) "ok" else "no")
        )
      }
    )
  })

  output$freq <- renderPlot({
    p <- freqs()
    A <- effects()
    par(mar = c(4.5, 4.5, 2.5, 1), las = 1)
    plot(NA, xlim = c(-0.1, 1.1), ylim = c(-0.1, 1.1), asp = 1, bty = "n",
         xlab = "SNP 1 frequency", ylab = "SNP 2 frequency",
         main = "Allele-frequency space", font.main = 1)
    rect(0, 0, 1, 1, border = col_line)
    s <- seq(0, 1, length.out = 101)
    w <- rowSums(A^2)
    v <- outer(s, s, function(x, y) {
      2 * (w[1] * x * (1 - x) + w[2] * y * (1 - y))
    })
    if (max(v) > 0) {
      contour(s, s, v, levels = max(v) * c(0.3, 0.55, 0.8), add = TRUE,
              lty = 2, col = col_line, drawlabels = FALSE)
    }
    points(0.5, 0.5, pch = 3, col = col_line)
    r <- result()
    if (!is.null(r)) {
      arrows(p[1], p[2], r$target[1], r$target[2],
             col = col_shift, lwd = 3, length = 0.12)
    }
    points(p[1], p[2], pch = 19, cex = 2, col = col_pop)
  }, res = 96)

  output$trait <- renderPlot({
    p <- freqs()
    A <- effects()
    z <- trait_mean(p, A)
    d <- shift()
    corners <- rbind(c(0, 0), c(1, 0), c(1, 1), c(0, 1)) %*% (2 * A)
    pad <- 0.75
    par(mar = c(4.5, 4.5, 2.5, 1), las = 1)
    plot(NA, xlim = range(corners[, 1]) + c(-pad, pad),
         ylim = range(corners[, 2]) + c(-pad, pad), asp = 1, bty = "n",
         xlab = "Trait 1", ylab = "Trait 2",
         main = "Trait space", font.main = 1)
    polygon(corners, col = col_region, border = col_line)
    polygon(ellipse_points(z, g_matrix(p, A)),
            col = adjustcolor(col_pop, 0.25), border = col_pop, lwd = 2)
    arrows(z[1], z[2], z[1] + d[1], z[2] + d[2],
           col = col_shift, lwd = 3, length = 0.12)
    points(z[1], z[2], pch = 19, cex = 1.3, col = col_pop)
  }, res = 96)
}

shinyApp(ui, server)