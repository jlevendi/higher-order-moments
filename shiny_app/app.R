###############################################################
# Higher-Order Moments: Interactive Classroom Explorer
# Companion to "The Importance of Higher-Order Moments"
###############################################################

library(shiny)
library(ggplot2)

# --- Distribution generators ---

rskewnorm <- function(n, mean = 100, var = 100, skew = 0) {
  if (abs(skew) < 1e-10) return(rnorm(n, mean, sqrt(var)))
  skew_from_delta <- function(delta) {
    b <- delta * sqrt(2 / pi)
    ((4 - pi) / 2) * b^3 / (1 - b^2)^1.5
  }
  delta <- uniroot(function(d) skew_from_delta(d) - skew,
                    c(-0.9999, 0.9999))$root
  omega <- sqrt(var / (1 - 2 * delta^2 / pi))
  xi    <- mean - omega * delta * sqrt(2 / pi)
  U1 <- rnorm(n); U2 <- rnorm(n)
  xi + omega * (delta * abs(U1) + sqrt(1 - delta^2) * U2)
}

rscaledt <- function(n, mean = 100, var = 100, kurtosis = 3.0) {
  if (abs(kurtosis - 3) < 1e-10) return(rnorm(n, mean, sqrt(var)))
  df    <- 4 + 6 / (kurtosis - 3)
  if (df <= 2) df <- 2.01
  scale <- sqrt(var * (df - 2) / df)
  mean + scale * rt(n, df)
}

generate_group <- function(n, mean, var, skew, kurt) {
  if (abs(skew) > 1e-10) {
    rskewnorm(n, mean, var, skew)
  } else if (abs(kurt - 3) > 1e-10) {
    rscaledt(n, mean, var, kurt)
  } else {
    rnorm(n, mean, sqrt(var))
  }
}


# --- UI ---

ui <- fluidPage(

  titlePanel("Higher-Order Moments Explorer"),

  sidebarLayout(
    sidebarPanel(
      width = 3,

      radioButtons("mechanism", "Hiring Mechanism",
                   choices = c("Threshold" = "threshold",
                               "Tournament" = "tournament"),
                   selected = "threshold"),

      hr(),

      radioButtons("moment", "Moment to Vary",
                   choices = c("Variance" = "variance",
                               "Skewness" = "skewness",
                               "Kurtosis" = "kurtosis"),
                   selected = "variance"),

      hr(),
      h4("Group A"),

      conditionalPanel(
        condition = "input.moment == 'variance'",
        sliderInput("var_A", "Variance", min = 50, max = 300, value = 100, step = 5)
      ),
      conditionalPanel(
        condition = "input.moment == 'skewness'",
        sliderInput("skew_A", "Skewness", min = -1.5, max = 1.5, value = 0, step = 0.1)
      ),
      conditionalPanel(
        condition = "input.moment == 'kurtosis'",
        sliderInput("kurt_A", "Kurtosis", min = 3.0, max = 10.0, value = 3.0, step = 0.1)
      ),

      h4("Group B"),

      conditionalPanel(
        condition = "input.moment == 'variance'",
        sliderInput("var_B", "Variance", min = 50, max = 300, value = 100, step = 5)
      ),
      conditionalPanel(
        condition = "input.moment == 'skewness'",
        sliderInput("skew_B", "Skewness", min = -1.5, max = 1.5, value = 0, step = 0.1)
      ),
      conditionalPanel(
        condition = "input.moment == 'kurtosis'",
        sliderInput("kurt_B", "Kurtosis", min = 3.0, max = 10.0, value = 3.0, step = 0.1)
      ),

      hr(),

      conditionalPanel(
        condition = "input.mechanism == 'threshold'",
        sliderInput("threshold", "Selection Threshold", min = 60, max = 140, value = 120, step = 1),
        radioButtons("tail_direction", "Which Tail?",
                     choices = c("Upper (who gets hired)" = "upper",
                                 "Lower (who falls below)" = "lower"),
                     selected = "upper")
      ),

      conditionalPanel(
        condition = "input.mechanism == 'tournament'",
        sliderInput("team_size", "Team Size (positions)", min = 5, max = 50, value = 10, step = 5),
        sliderInput("n_rounds", "Hiring Rounds", min = 100, max = 10000, value = 6000, step = 100),
        sliderInput("n_reps", "MC Replications", min = 100, max = 5000, value = 500, step = 100)
      ),

      hr(),
      actionButton("run", "Run Simulation", class = "btn-primary btn-lg btn-block")
    ),

    mainPanel(
      width = 9,
      fluidRow(
        column(12, plotOutput("dist_plot", height = "300px"))
      ),
      fluidRow(
        column(6, plotOutput("bar_plot", height = "300px")),
        column(6, plotOutput("result_plot", height = "300px"))
      ),
      fluidRow(
        column(12,
               wellPanel(
                 htmlOutput("results_text")
               ))
      )
    )
  )
)


# --- Server ---

server <- function(input, output, session) {

  # Get current parameters for both groups
  params <- reactive({
    moment <- input$moment
    var_A <- if (moment == "variance") input$var_A else 100
    var_B <- if (moment == "variance") input$var_B else 100
    skew_A <- if (moment == "skewness") input$skew_A else 0
    skew_B <- if (moment == "skewness") input$skew_B else 0
    kurt_A <- if (moment == "kurtosis") input$kurt_A else 3.0
    kurt_B <- if (moment == "kurtosis") input$kurt_B else 3.0

    list(var_A = var_A, var_B = var_B,
         skew_A = skew_A, skew_B = skew_B,
         kurt_A = kurt_A, kurt_B = kurt_B)
  })


  # --- Distribution plot (updates without button) ---

  output$dist_plot <- renderPlot({
    p <- params()
    n_kde <- 100000

    A <- generate_group(n_kde, 100, p$var_A, p$skew_A, p$kurt_A)
    B <- generate_group(n_kde, 100, p$var_B, p$skew_B, p$kurt_B)

    dens_A <- density(A, n = 512, from = 55, to = 145)
    dens_B <- density(B, n = 512, from = 55, to = 145)

    moment <- input$moment
    if (moment == "variance") {
      lab_A <- paste0("Group A: Var = ", p$var_A)
      lab_B <- paste0("Group B: Var = ", p$var_B)
    } else if (moment == "skewness") {
      lab_A <- paste0("Group A: Skew = ", p$skew_A)
      lab_B <- paste0("Group B: Skew = ", p$skew_B)
    } else {
      lab_A <- paste0("Group A: Kurt = ", p$kurt_A)
      lab_B <- paste0("Group B: Kurt = ", p$kurt_B)
    }

    df <- data.frame(
      x = c(dens_A$x, dens_B$x),
      y = c(dens_A$y, dens_B$y),
      Group = rep(c(lab_A, lab_B), each = length(dens_A$x))
    )

    g <- ggplot(df, aes(x = x, y = y, color = Group, linetype = Group)) +
      geom_line(linewidth = 0.8) +
      scale_color_manual(values = c("black", "firebrick")) +
      scale_linetype_manual(values = c("solid", "dashed")) +
      labs(title = "Distributions of Group A and Group B",
           x = "Ability", y = "") +
      scale_y_continuous(labels = NULL) +
      theme_minimal(base_size = 14) +
      theme(
        legend.position = c(0.15, 0.85),
        legend.background = element_rect(fill = alpha("white", 0.8), color = NA),
        panel.grid.minor = element_blank()
      )

    # Add threshold line if in threshold mode
    if (input$mechanism == "threshold") {
      thresh <- input$threshold
      g <- g + geom_vline(xintercept = thresh, linetype = "dashed", color = "black", linewidth = 0.8) +
        annotate("text", x = thresh + 1, y = max(df$y) * 0.95,
                 label = ifelse(input$tail_direction == "upper", "Threshold", "Cutoff"),
                 hjust = 0, size = 3.5, fontface = "bold", color = "black")
    }

    g
  })


  # --- Simulation (runs on button click) ---

  sim_results <- eventReactive(input$run, {
    p <- params()

    if (input$mechanism == "threshold") {
      # Threshold hiring
      n_sim <- 1000000
      A <- generate_group(n_sim, 100, p$var_A, p$skew_A, p$kurt_A)
      B <- generate_group(n_sim, 100, p$var_B, p$skew_B, p$kurt_B)

      thresh <- input$threshold

      if (input$tail_direction == "upper") {
        cA <- sum(A >= thresh)
        cB <- sum(B >= thresh)
        pct_A <- cA / n_sim * 100
        pct_B <- cB / n_sim * 100
        share_A <- cA / (cA + cB)
        share_B <- cB / (cA + cB)
        label <- paste0("Above threshold (", thresh, ")")
      } else {
        cA <- sum(A <= thresh)
        cB <- sum(B <= thresh)
        pct_A <- cA / n_sim * 100
        pct_B <- cB / n_sim * 100
        share_A <- cA / (cA + cB)
        share_B <- cB / (cA + cB)
        label <- paste0("Below cutoff (", thresh, ")")
      }

      list(type = "threshold",
           pct_A = pct_A, pct_B = pct_B,
           share_A = share_A, share_B = share_B,
           label = label,
           tail = input$tail_direction)

    } else {
      # Tournament hiring
      team_size <- input$team_size
      n_rounds  <- input$n_rounds
      n_reps    <- input$n_reps
      total     <- team_size + n_rounds

      pct_B <- numeric(n_reps)

      withProgress(message = "Running simulation...", value = 0, {
        for (i in 1:n_reps) {
          A <- generate_group(total, 100, p$var_A, p$skew_A, p$kurt_A)
          B <- generate_group(total, 100, p$var_B, p$skew_B, p$kurt_B)
          abilities <- c(A, B)
          is_B <- c(rep(0, total), rep(1, total))
          top_idx <- order(abilities, decreasing = TRUE)[1:team_size]
          pct_B[i] <- mean(is_B[top_idx])
          if (i %% 50 == 0) incProgress(50 / n_reps)
        }
      })

      list(type = "tournament",
           pct_B = pct_B,
           mean_B = mean(pct_B),
           team_size = team_size,
           n_rounds = n_rounds,
           n_reps = n_reps)
    }
  })


  # --- Bar chart (shown for both mechanisms) ---

  output$bar_plot <- renderPlot({
    res <- sim_results()

    if (res$type == "threshold") {
      df <- data.frame(
        Group = c("Group A", "Group B"),
        Share = c(res$share_A * 100, res$share_B * 100)
      )
      title_text <- paste("Shares:", res$label)
    } else {
      df <- data.frame(
        Group = c("Group A", "Group B"),
        Share = c((1 - res$mean_B) * 100, res$mean_B * 100)
      )
      title_text <- "Average Employment Shares"
    }

    df$Group <- factor(df$Group, levels = c("Group A", "Group B"))

    ggplot(df, aes(x = Group, y = Share, fill = Group)) +
      geom_col(width = 0.5) +
      geom_hline(yintercept = 50, linetype = "dashed", color = "grey50") +
      geom_text(aes(label = paste0(round(Share, 1), "%")),
                vjust = -0.5, size = 5) +
      scale_fill_manual(values = c("black", "firebrick")) +
      labs(title = title_text, y = "Share (%)") +
      scale_y_continuous(limits = c(0, 105)) +
      theme_minimal(base_size = 14) +
      theme(legend.position = "none",
            panel.grid.major.x = element_blank())
  })


  # --- Histogram (tournament only; blank for threshold) ---

  output$result_plot <- renderPlot({
    res <- sim_results()

    if (res$type == "tournament") {
      df <- data.frame(pct_B = res$pct_B * 100)

      ggplot(df, aes(x = pct_B)) +
        geom_histogram(binwidth = 10, fill = "steelblue", color = "white",
                       boundary = 0) +
        geom_vline(xintercept = res$mean_B * 100, linetype = "solid",
                   color = "firebrick", linewidth = 1) +
        annotate("text", x = res$mean_B * 100 + 2, y = Inf,
                 label = paste0("Mean = ", round(res$mean_B * 100, 1), "%"),
                 vjust = 2, hjust = 0, size = 4, color = "firebrick") +
        labs(title = paste0("Distribution Across ", res$n_reps, " Replications"),
             x = "Group-B Employment (%)",
             y = "Count") +
        scale_x_continuous(limits = c(-5, 105), breaks = seq(0, 100, 10)) +
        theme_minimal(base_size = 14) +
        theme(panel.grid.minor = element_blank())

    } else {
      # Empty plot for threshold mode (bar chart tells the whole story)
      ggplot() + theme_void()
    }
  })


  # --- Results text ---

  output$results_text <- renderUI({
    res <- sim_results()

    if (res$type == "threshold") {
      direction <- if (res$tail == "upper") "exceed the threshold" else "fall below the cutoff"

      HTML(paste0(
        "<b>Group A:</b> ", round(res$pct_A, 2), "% ", direction,
        " &nbsp;&nbsp; <b>Group B:</b> ", round(res$pct_B, 2), "% ", direction,
        " &nbsp;&nbsp; | &nbsp;&nbsp; ",
        "<b>Of those selected:</b> Group A: <b>", round(res$share_A * 100, 1), "%</b>, ",
        "Group B: <b>", round(res$share_B * 100, 1), "%</b>"
      ))

    } else {
      pct0 <- round(mean(res$pct_B == 0) * 100, 1)
      pct_majority_A <- round(mean(res$pct_B < 0.5) * 100, 1)

      HTML(paste0(
        "<b>Mean Group-B share:</b> ", round(res$mean_B * 100, 1), "%",
        " &nbsp;&nbsp; | &nbsp;&nbsp; ",
        "<b>Group B shut out:</b> ", pct0, "% of runs",
        " &nbsp;&nbsp; | &nbsp;&nbsp; ",
        "<b>Group A majority:</b> ", pct_majority_A, "% of runs"
      ))
    }
  })
}

shinyApp(ui, server)
