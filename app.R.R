# Stage 1-first Deming-constrained signal task prototype
# Revised version: adds RMS orthogonal noise control and optional vertical sliding.
#
# Design logic:
#   1. Generate Stage 1 first around a latent target line.
#   2. Generate orthogonal offsets and rescale them so realized RMS orthogonal
#      distance equals the requested noise level.
#   3. Reject clouds with any point exceeding the orthogonal distance bound.
#   4. Use Deming/orthogonal slope checks for Stage 1 and Stage 2 acceptance.
#   5. Optionally slide the accepted cloud vertically so the Deming fit passes
#      through the latent target line at the display center.
#
# To run:
#   install.packages("shiny")  # if needed
#   shiny::runApp("stage1_first_deming_rms_sliding_app.R")

library(shiny)

# ---------- Deming / orthogonal regression ----------
deming_fit <- function(x, y, lambda = 1) {
  xbar <- mean(x)
  ybar <- mean(y)

  Sxx <- mean((x - xbar)^2)
  Syy <- mean((y - ybar)^2)
  Sxy <- mean((x - xbar) * (y - ybar))

  if (abs(Sxy) < 1e-12) {
    slope <- 0
  } else {
    slope <- (Syy - lambda * Sxx +
                sqrt((Syy - lambda * Sxx)^2 + 4 * lambda * Sxy^2)) /
      (2 * Sxy)
  }

  intercept <- ybar - slope * xbar
  list(intercept = intercept, slope = slope)
}

# ---------- Draw bounded offsets with target RMS orthogonal distance ----------
draw_bounded_rms_noise <- function(n, target_rms, bound, max_iter = 5000) {
  if (target_rms <= 0) return(rep(0, n))

  for (i in seq_len(max_iter)) {
    d <- rnorm(n, mean = 0, sd = 1)
    d <- d - mean(d)
    current_rms <- sqrt(mean(d^2))
    if (!is.finite(current_rms) || current_rms < 1e-12) next

    d <- d / current_rms * target_rms

    if (all(abs(d) <= bound)) return(d)
  }
  NULL
}

# ---------- Generate dots around a latent line using orthogonal noise ----------
generate_cloud <- function(target_slope,
                           n_dots,
                           target_rms,
                           bound,
                           t_range = 0.42,
                           center_x = 0.5,
                           center_y = 0.5,
                           source = "dots",
                           slide_to_center = TRUE) {

  # Even spacing along the latent line keeps the intended structure more stable.
  t_vals <- seq(-t_range, t_range, length.out = n_dots)

  v_line <- c(1, target_slope)
  v_line <- v_line / sqrt(sum(v_line^2))

  v_perp <- c(-target_slope, 1)
  v_perp <- v_perp / sqrt(sum(v_perp^2))

  d <- draw_bounded_rms_noise(n_dots, target_rms, bound)
  if (is.null(d)) return(NULL)

  x <- center_x + t_vals * v_line[1] + d * v_perp[1]
  y <- center_y + t_vals * v_line[2] + d * v_perp[2]

  if (any(x < 0 | x > 1 | y < 0 | y > 1)) return(NULL)

  dem <- deming_fit(x, y)
  slide_delta <- 0

  if (slide_to_center) {
    target_y_at_center <- center_y
    dem_y_at_center <- dem$intercept + dem$slope * center_x
    slide_delta <- target_y_at_center - dem_y_at_center
    y <- y + slide_delta

    if (any(y < 0 | y > 1)) return(NULL)
    dem <- deming_fit(x, y)
  }

  out <- data.frame(
    x = x,
    y = y,
    t = t_vals,
    orthogonal_noise = d,
    source = source,
    stringsAsFactors = FALSE
  )

  attr(out, "deming_slope") <- dem$slope
  attr(out, "deming_intercept") <- dem$intercept
  attr(out, "slide_delta") <- slide_delta
  attr(out, "realized_rms_noise") <- sqrt(mean(d^2))
  attr(out, "max_abs_noise") <- max(abs(d))
  out
}

# ---------- Main two-stage generator ----------
make_two_stage_trial <- function(target_slope = 0.10,
                                 n_stage1 = 8,
                                 n_stage2 = 20,
                                 rms_stage1 = 0.12,
                                 rms_added = 0.12,
                                 bound = 0.28,
                                 stage1_tol = 0.08,
                                 stage2_tol = 0.03,
                                 require_stage2_not_worse = TRUE,
                                 slide_to_center = TRUE,
                                 max_stage1_tries = 2000,
                                 max_added_tries = 2000) {

  if (n_stage1 >= n_stage2) stop("Stage 1 dots must be fewer than Stage 2 dots.")
  n_added <- n_stage2 - n_stage1

  for (s1_try in seq_len(max_stage1_tries)) {
    stage1 <- generate_cloud(
      target_slope = target_slope,
      n_dots = n_stage1,
      target_rms = rms_stage1,
      bound = bound,
      source = "Stage 1",
      slide_to_center = slide_to_center
    )

    if (is.null(stage1)) next

    dem1_slope <- attr(stage1, "deming_slope")
    s1_error <- abs(dem1_slope - target_slope)

    if (s1_error > stage1_tol) next

    for (add_try in seq_len(max_added_tries)) {
      added <- generate_cloud(
        target_slope = target_slope,
        n_dots = n_added,
        target_rms = rms_added,
        bound = bound,
        source = "Added at Stage 2",
        slide_to_center = FALSE
      )

      if (is.null(added)) next

      stage2 <- rbind(stage1, added)
      dem2 <- deming_fit(stage2$x, stage2$y)
      slide_delta_stage2 <- 0

      if (slide_to_center) {
        dem_y_at_center <- dem2$intercept + dem2$slope * 0.5
        slide_delta_stage2 <- 0.5 - dem_y_at_center
        stage2$y <- stage2$y + slide_delta_stage2
        if (any(stage2$y < 0 | stage2$y > 1)) next
        dem2 <- deming_fit(stage2$x, stage2$y)
      }

      dem2_slope <- dem2$slope
      s2_error <- abs(dem2_slope - target_slope)

      if (s2_error > stage2_tol) next
      if (require_stage2_not_worse && s2_error > s1_error) next

      attr(stage1, "target_slope") <- target_slope
      attr(stage1, "s1_try") <- s1_try
      attr(stage1, "stage1_error") <- s1_error

      attr(stage2, "target_slope") <- target_slope
      attr(stage2, "deming_slope") <- dem2_slope
      attr(stage2, "deming_intercept") <- dem2$intercept
      attr(stage2, "stage2_error") <- s2_error
      attr(stage2, "s1_try") <- s1_try
      attr(stage2, "added_try") <- add_try
      attr(stage2, "n_added") <- n_added
      attr(stage2, "slide_delta") <- slide_delta_stage2
      attr(stage2, "realized_rms_noise_stage1") <- attr(stage1, "realized_rms_noise")
      attr(stage2, "realized_rms_noise_added") <- attr(added, "realized_rms_noise")
      attr(stage2, "max_abs_noise_stage1") <- attr(stage1, "max_abs_noise")
      attr(stage2, "max_abs_noise_added") <- attr(added, "max_abs_noise")

      # Preserve stage/source labels after the Stage 2 slide.
      stage2$source <- c(rep("Stage 1", nrow(stage1)), rep("Added at Stage 2", nrow(added)))

      return(list(stage1 = stage1, stage2 = stage2, added = added))
    }
  }

  NULL
}

# ---------- Plot helper ----------
draw_trial_panel <- function(d,
                             title_text,
                             target_slope,
                             show_target = TRUE,
                             show_deming = TRUE,
                             highlight_added = FALSE) {
  point_cols <- rep("black", nrow(d))
  if (highlight_added && "source" %in% names(d)) {
    point_cols[d$source == "Added at Stage 2"] <- "gray70"
  }

  plot(
    d$x, d$y,
    xlim = c(0, 1), ylim = c(0, 1),
    pch = 19, cex = 1.65,
    col = point_cols,
    xlab = "", ylab = "",
    axes = FALSE,
    main = title_text
  )
  box()

  if (show_target) {
    target_intercept <- 0.5 - target_slope * 0.5
    abline(a = target_intercept, b = target_slope, col = "blue", lty = 2, lwd = 2.5)
  }

  if (show_deming) {
    abline(a = attr(d, "deming_intercept"),
           b = attr(d, "deming_slope"),
           col = "darkgreen", lwd = 2.5)
  }
}

# ---------- UI ----------
ui <- fluidPage(
  titlePanel("Two-Stage Dot Task: Stage 1 First + RMS Noise + Sliding"),

  sidebarLayout(
    sidebarPanel(
      tags$h4("Latent structure"),
      sliderInput("slope", "Target slope:",
                  min = -0.40, max = 0.40, value = 0.10, step = 0.01),

      tags$h4("Dots"),
      sliderInput("n1", "Stage 1 dots:",
                  min = 4, max = 25, value = 8, step = 1),
      sliderInput("n2", "Stage 2 total dots:",
                  min = 6, max = 60, value = 20, step = 1),

      tags$h4("Noise"),
      sliderInput("noise1", "Stage 1 orthogonal noise RMS:",
                  min = 0.00, max = 0.30, value = 0.12, step = 0.01),
      sliderInput("noise_added", "Added-dot orthogonal noise RMS:",
                  min = 0.00, max = 0.30, value = 0.12, step = 0.01),
      sliderInput("bound", "Orthogonal noise bound:",
                  min = 0.03, max = 0.45, value = 0.28, step = 0.01),

      tags$h4("Deming regeneration rules"),
      sliderInput("tol1", "Stage 1 slope tolerance:",
                  min = 0.005, max = 0.20, value = 0.08, step = 0.005),
      sliderInput("tol2", "Stage 2 slope tolerance:",
                  min = 0.005, max = 0.10, value = 0.03, step = 0.005),
      checkboxInput("not_worse", "Require Stage 2 slope to be at least as close to target as Stage 1", TRUE),
      checkboxInput("slide_center", "Slide accepted displays vertically to align Deming fit at center", TRUE),

      tags$h4("Display"),
      checkboxInput("show_target", "Show latent target line", TRUE),
      checkboxInput("show_deming", "Show Deming fit", TRUE),
      checkboxInput("highlight_added", "Show added Stage 2 dots in gray", TRUE),

      numericInput("tries1", "Max Stage 1 tries:", value = 2000, min = 100, step = 100),
      numericInput("tries2", "Max added-dot tries:", value = 2000, min = 100, step = 100),

      actionButton("regen", "Generate Trial")
    ),

    mainPanel(
      plotOutput("stage1plot", height = "330px"),
      plotOutput("stage2plot", height = "330px"),
      tags$hr(),
      verbatimTextOutput("info")
    )
  )
)

# ---------- Server ----------
server <- function(input, output, session) {

  trial <- eventReactive(input$regen, {
    validate(need(input$n1 < input$n2, "Stage 1 dots must be fewer than Stage 2 dots."))
    validate(need(input$bound >= max(input$noise1, input$noise_added),
                  "Orthogonal noise bound must be at least as large as each RMS noise setting."))

    make_two_stage_trial(
      target_slope = input$slope,
      n_stage1 = input$n1,
      n_stage2 = input$n2,
      rms_stage1 = input$noise1,
      rms_added = input$noise_added,
      bound = input$bound,
      stage1_tol = input$tol1,
      stage2_tol = input$tol2,
      require_stage2_not_worse = input$not_worse,
      slide_to_center = input$slide_center,
      max_stage1_tries = input$tries1,
      max_added_tries = input$tries2
    )
  }, ignoreInit = FALSE)

  output$stage1plot <- renderPlot({
    tr <- trial()
    validate(need(!is.null(tr), "No valid trial found. Loosen tolerances, reduce noise, increase bound, or increase tries."))

    draw_trial_panel(
      d = tr$stage1,
      title_text = "Stage 1: initial evidence",
      target_slope = input$slope,
      show_target = input$show_target,
      show_deming = input$show_deming,
      highlight_added = FALSE
    )
  })

  output$stage2plot <- renderPlot({
    tr <- trial()
    validate(need(!is.null(tr), "No valid trial found. Loosen tolerances, reduce noise, increase bound, or increase tries."))

    draw_trial_panel(
      d = tr$stage2,
      title_text = "Stage 2: Stage 1 plus added evidence",
      target_slope = input$slope,
      show_target = input$show_target,
      show_deming = input$show_deming,
      highlight_added = input$highlight_added
    )
  })

  output$info <- renderPrint({
    tr <- trial()

    if (is.null(tr)) {
      cat("No valid trial found.\n")
      cat("Try: loosen Stage 1/Stage 2 tolerances, lower noise, increase bound, or increase tries.\n")
      return()
    }

    d1 <- tr$stage1
    d2 <- tr$stage2

    cat("Generation logic: Stage 1 first; Stage 2 adds independent dots from same latent line.\n\n")
    cat("Target slope:                      ", round(attr(d2, "target_slope"), 4), "\n")
    cat("Stage 1 Deming slope:              ", round(attr(d1, "deming_slope"), 4), "\n")
    cat("Stage 2 Deming slope:              ", round(attr(d2, "deming_slope"), 4), "\n")
    cat("Stage 1 absolute error:            ", round(attr(d1, "stage1_error"), 4), "\n")
    cat("Stage 2 absolute error:            ", round(attr(d2, "stage2_error"), 4), "\n")
    cat("Stage 1 realized RMS noise:        ", round(attr(d1, "realized_rms_noise"), 4), "\n")
    cat("Added-dot realized RMS noise:      ", round(attr(d2, "realized_rms_noise_added"), 4), "\n")
    cat("Stage 1 max abs orth. distance:    ", round(attr(d1, "max_abs_noise"), 4), "\n")
    cat("Added-dot max abs orth. distance:  ", round(attr(d2, "max_abs_noise_added"), 4), "\n")
    cat("Stage 1 slide delta:               ", round(attr(d1, "slide_delta"), 4), "\n")
    cat("Stage 2 slide delta:               ", round(attr(d2, "slide_delta"), 4), "\n")
    cat("Stage 1 tries used:                ", attr(d2, "s1_try"), "\n")
    cat("Added-dot tries used:              ", attr(d2, "added_try"), "\n")
    cat("Stage 1 dots:                      ", nrow(d1), "\n")
    cat("Stage 2 total dots:                ", nrow(d2), "\n")
    cat("New dots added at Stage 2:         ", attr(d2, "n_added"), "\n")
    cat("\nInterpretation:\n")
    cat("- Blue dashed line = latent target line, shown only for diagnosis.\n")
    cat("- Green line = Deming/orthogonal fit, used for regeneration diagnostics.\n")
    cat("- Noise is controlled by realized RMS orthogonal distance from the latent line.\n")
    cat("- The orthogonal distance bound prevents extreme outlier points.\n")
    cat("- If sliding is enabled, accepted displays are shifted vertically to align the Deming fit at the display center.\n")
    cat("- Stage 1 is not selected as a subset from Stage 2.\n")
    cat("- Stage 2 is accepted only when the full display's Deming slope stays close to target.\n")
  })
}

shinyApp(ui = ui, server = server)
