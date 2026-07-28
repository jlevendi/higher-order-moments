###############################################################
# Generate publication-quality graphs for
# "Employment Differences from Higher Order Moments"
###############################################################

library(ggplot2)
library(scales)
library(patchwork)

set.seed(2024)

graph_dir <- file.path(getwd(), "graphs")

# ---- Shared theme ----
theme_paper <- theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "grey90"),
    axis.line        = element_line(color = "black", linewidth = 0.3),
    axis.ticks       = element_line(color = "black", linewidth = 0.3),
    plot.title       = element_text(face = "bold", size = 13, hjust = 0.5),
    plot.subtitle    = element_text(size = 10, hjust = 0.5, color = "grey30"),
    legend.position  = c(0.15, 0.85),
    legend.background = element_rect(fill = alpha("white", 0.8), color = NA),
    legend.key.width  = unit(1.2, "cm")
  )

# Legend labels per figure (set before each plot)
var_labels  <- c("Group A: Variance = 125", "Group B: Variance = 100")
skew_labels <- c("Group A: Skewness = 0", "Group B: Skewness = \u20130.5")
kurt_labels <- c("Group A: Kurtosis = 3.2", "Group B: Kurtosis = 3.0")

make_scales <- function(labels) {
  list(
    scale_color_manual(values = setNames(c("black", "grey50"), labels)),
    scale_linetype_manual(values = setNames(c("solid", "dashed"), labels)),
    scale_fill_manual(values = setNames(c(alpha("steelblue", 0.3),
                                          alpha("firebrick", 0.3)), labels))
  )
}


# ---- Helper: skew-normal generator ----
generate_skewnormal <- function(n, target_mean = 100, target_var = 100,
                                target_skew = -0.5) {
  if (abs(target_skew) < 1e-10) return(rnorm(n, target_mean, sqrt(target_var)))
  skew_from_delta <- function(delta) {
    b <- delta * sqrt(2 / pi)
    ((4 - pi) / 2) * b^3 / (1 - b^2)^1.5
  }
  delta <- uniroot(function(d) skew_from_delta(d) - target_skew,
                    c(-0.9999, 0.9999))$root
  omega <- sqrt(target_var / (1 - 2 * delta^2 / pi))
  xi    <- target_mean - omega * delta * sqrt(2 / pi)
  U1 <- rnorm(n); U2 <- rnorm(n)
  xi + omega * (delta * abs(U1) + sqrt(1 - delta^2) * U2)
}


###############################################################
# FIGURE 1: Variance — Two distributions + threshold shading
###############################################################

threshold <- 120
x_seq <- seq(60, 140, length.out = 500)

df_var <- data.frame(
  x = rep(x_seq, 2),
  density = c(dnorm(x_seq, 100, sqrt(125)),
              dnorm(x_seq, 100, sqrt(100))),
  Group = rep(var_labels, each = length(x_seq))
)

df_shade_var <- df_var[df_var$x >= threshold, ]

fig1 <- ggplot(df_var, aes(x = x, y = density, color = Group, linetype = Group)) +
  geom_area(data = df_shade_var[df_shade_var$Group == var_labels[1], ],
            aes(fill = Group), alpha = 0.3, color = NA) +
  geom_area(data = df_shade_var[df_shade_var$Group == var_labels[2], ],
            aes(fill = Group), alpha = 0.3, color = NA) +
  geom_line(linewidth = 0.7) +
  geom_vline(xintercept = threshold, linetype = "dashed", color = "black", linewidth = 0.8) +
  annotate("text", x = threshold + 1, y = max(df_var$density) * 0.95,
           label = "Threshold", hjust = 0, size = 3.2, fontface = "bold", color = "black") +
  make_scales(var_labels) +
  labs(title = "Threshold Hiring: Different Variances",
       x = "Ability", y = "") +
  scale_y_continuous(labels = NULL) +
  guides(fill = "none") +
  theme_paper

ggsave(file.path(graph_dir, "fig1_threshold_variance.pdf"),
       fig1, width = 7, height = 4.5)
ggsave(file.path(graph_dir, "fig1_threshold_variance.jpg"),
       fig1, width = 7, height = 4.5, dpi = 300)
cat("Figure 1 saved.\n")


###############################################################
# FIGURE 2: Skewness — Two distributions
###############################################################

n_kde <- 200000
data_A_skew <- rnorm(n_kde, 100, 10)
data_B_skew <- generate_skewnormal(n_kde, 100, 100, -0.5)

dens_A <- density(data_A_skew, n = 512, from = 60, to = 140)
dens_B <- density(data_B_skew, n = 512, from = 60, to = 140)

df_skew <- data.frame(
  x = c(dens_A$x, dens_B$x),
  density = c(dens_A$y, dens_B$y),
  Group = rep(skew_labels, each = length(dens_A$x))
)

df_shade_skew <- df_skew[df_skew$x >= threshold, ]

fig2 <- ggplot(df_skew, aes(x = x, y = density, color = Group, linetype = Group)) +
  geom_area(data = df_shade_skew[df_shade_skew$Group == skew_labels[1], ],
            aes(fill = Group), alpha = 0.3, color = NA) +
  geom_area(data = df_shade_skew[df_shade_skew$Group == skew_labels[2], ],
            aes(fill = Group), alpha = 0.3, color = NA) +
  geom_line(linewidth = 0.7) +
  geom_vline(xintercept = threshold, linetype = "dashed", color = "black", linewidth = 0.8) +
  annotate("text", x = threshold + 1, y = max(df_skew$density) * 0.95,
           label = "Threshold", hjust = 0, size = 3.2, fontface = "bold", color = "black") +
  make_scales(skew_labels) +
  labs(title = "Threshold Hiring: Different Skewness",
       x = "Ability", y = "") +
  scale_y_continuous(labels = NULL) +
  guides(fill = "none") +
  theme_paper

ggsave(file.path(graph_dir, "fig2_threshold_skewness.pdf"),
       fig2, width = 7, height = 4.5)
ggsave(file.path(graph_dir, "fig2_threshold_skewness.jpg"),
       fig2, width = 7, height = 4.5, dpi = 300)
cat("Figure 2 saved.\n")


###############################################################
# FIGURE 3: Kurtosis — Two distributions
###############################################################

df_kurt_34 <- 34
scale_t <- sqrt(100 * (df_kurt_34 - 2) / df_kurt_34)
data_A_kurt <- 100 + scale_t * rt(n_kde, df_kurt_34)
data_B_kurt <- rnorm(n_kde, 100, 10)

dens_A <- density(data_A_kurt, n = 512, from = 60, to = 140)
dens_B <- density(data_B_kurt, n = 512, from = 60, to = 140)

df_kurt <- data.frame(
  x = c(dens_A$x, dens_B$x),
  density = c(dens_A$y, dens_B$y),
  Group = rep(kurt_labels, each = length(dens_A$x))
)

df_shade_kurt <- df_kurt[df_kurt$x >= threshold, ]

fig3 <- ggplot(df_kurt, aes(x = x, y = density, color = Group, linetype = Group)) +
  geom_area(data = df_shade_kurt[df_shade_kurt$Group == kurt_labels[1], ],
            aes(fill = Group), alpha = 0.3, color = NA) +
  geom_area(data = df_shade_kurt[df_shade_kurt$Group == kurt_labels[2], ],
            aes(fill = Group), alpha = 0.3, color = NA) +
  geom_line(linewidth = 0.7) +
  geom_vline(xintercept = threshold, linetype = "dashed", color = "black", linewidth = 0.8) +
  annotate("text", x = threshold + 1, y = max(df_kurt$density) * 0.95,
           label = "Threshold", hjust = 0, size = 3.2, fontface = "bold", color = "black") +
  make_scales(kurt_labels) +
  labs(title = "Threshold Hiring: Different Kurtosis",
       x = "Ability", y = "") +
  scale_y_continuous(labels = NULL) +
  guides(fill = "none") +
  theme_paper

ggsave(file.path(graph_dir, "fig3_threshold_kurtosis.pdf"),
       fig3, width = 7, height = 4.5)
ggsave(file.path(graph_dir, "fig3_threshold_kurtosis.jpg"),
       fig3, width = 7, height = 4.5, dpi = 300)
cat("Figure 3 saved.\n")


###############################################################
# FIGURE 4: Dynamics — Average Pct B over time
###############################################################

cat("Computing dynamics (this takes a minute)...\n")

team_size <- 10
time_points <- c(50, 100, 250, 500, 1000, 2000, 4000, 6000)
n_reps_dyn <- 1000  # fewer reps for speed; enough for smooth averages

# Skew-normal parameters
sn_delta <- uniroot(function(d) {
  b <- d * sqrt(2/pi); ((4-pi)/2) * b^3 / (1 - b^2)^1.5 - (-0.5)
}, c(-0.9999, 0.9999))$root
sn_omega <- sqrt(100 / (1 - 2 * sn_delta^2 / pi))
sn_xi    <- 100 - sn_omega * sn_delta * sqrt(2 / pi)

# Scaled t parameters
t_df    <- 34
t_scale <- sqrt(100 * (t_df - 2) / t_df)

dynamics <- data.frame()

for (moment_type in c("Variance", "Skewness", "Kurtosis")) {
  for (tp in time_points) {
    total_per_group <- team_size + tp
    pct_B_vals <- numeric(n_reps_dyn)

    for (i in 1:n_reps_dyn) {
      if (moment_type == "Variance") {
        A <- rnorm(total_per_group, 100, sqrt(125))
        B <- rnorm(total_per_group, 100, sqrt(100))
      } else if (moment_type == "Skewness") {
        A <- rnorm(total_per_group, 100, 10)
        U1 <- rnorm(total_per_group); U2 <- rnorm(total_per_group)
        B <- sn_xi + sn_omega * (sn_delta * abs(U1) + sqrt(1 - sn_delta^2) * U2)
      } else {
        A <- 100 + t_scale * rt(total_per_group, t_df)
        B <- rnorm(total_per_group, 100, 10)
      }

      abilities <- c(A, B)
      is_B <- c(rep(0, total_per_group), rep(1, total_per_group))
      top_idx <- order(abilities, decreasing = TRUE)[1:team_size]
      pct_B_vals[i] <- mean(is_B[top_idx])
    }

    dynamics <- rbind(dynamics, data.frame(
      Moment = moment_type,
      Rounds = tp,
      MeanPctB = mean(pct_B_vals) * 100
    ))
  }
  cat(paste0("  ", moment_type, " dynamics done.\n"))
}

# Add time=0 baseline (50/50)
for (m in c("Variance", "Skewness", "Kurtosis")) {
  dynamics <- rbind(dynamics, data.frame(Moment = m, Rounds = 0, MeanPctB = 50))
}

dynamics$Moment <- factor(dynamics$Moment,
                          levels = c("Skewness", "Variance", "Kurtosis"))

fig4 <- ggplot(dynamics, aes(x = Rounds, y = MeanPctB,
                             color = Moment, linetype = Moment)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.8) +
  scale_color_manual(values = c("Variance" = "black",
                                "Skewness" = "grey40",
                                "Kurtosis" = "grey65")) +
  scale_linetype_manual(values = c("Variance" = "solid",
                                   "Skewness" = "dashed",
                                   "Kurtosis" = "dotted")) +
  labs(title = "Tournament Hiring: Group-B Employment Over Time",
       x = "Hiring Rounds",
       y = "Average % Group-B Employees") +
  scale_y_continuous(limits = c(0, 55), breaks = seq(0, 50, 10)) +
  scale_x_continuous(labels = comma) +
  theme_paper +
  theme(legend.position = c(0.85, 0.85))

ggsave(file.path(graph_dir, "fig4_dynamics.pdf"),
       fig4, width = 7, height = 4.5)
ggsave(file.path(graph_dir, "fig4_dynamics.jpg"),
       fig4, width = 7, height = 4.5, dpi = 300)
cat("Figure 4 saved.\n")


cat("\nAll graphs saved to:", graph_dir, "\n")
