#############################################################
# Higher Order Moments and Employment Gaps (v2)
#############################################################

rm(list = ls())
set.seed(2024)

threshold      <- 120
mean_ability   <- 100
var_A_variance <- 125
var_B_variance <- 100
n_threshold    <- 1000000
n_reps         <- 5000
n_rounds       <- 6000
team_size      <- 10


#############################################################
# DISTRIBUTION FUNCTIONS
#############################################################

rskewnorm <- function(n, mean = 100, var = 100, skew = -0.5) {
  # Generates n draws from a skew-normal distribution
  # with specified mean, variance, and skewness.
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

rscaledt <- function(n, mean = 100, var = 100, kurtosis = 3.2) {
  # Generates n draws from a scaled t-distribution
  # with specified mean, variance, and kurtosis.
  if (abs(kurtosis - 3) < 1e-10) return(rnorm(n, mean, sqrt(var)))

  df    <- 4 + 6 / (kurtosis - 3)
  scale <- sqrt(var * (df - 2) / df)
  mean + scale * rt(n, df)
}


#############################################################
# PART 1: THRESHOLD HIRING
#############################################################

# 1a. Variance case (analytical)
p_A <- pnorm(threshold, 100, sqrt(125), lower.tail = FALSE)
p_B <- pnorm(threshold, 100, sqrt(100), lower.tail = FALSE)
pctB_var_thresh <- p_B / (p_A + p_B)

cat(sprintf("  P(A >= %d) = %.4f = %.2f%%\n", threshold, p_A, p_A * 100))
cat(sprintf("  P(B >= %d) = %.4f = %.2f%%\n", threshold, p_B, p_B * 100))
cat(sprintf("  Pct B hired = %.3f (analytical)\n", pctB_var_thresh))


# 1b. Skewness case (simulation)
A <- rskewnorm(n_threshold, 100, 100, skew = 0)
B <- rskewnorm(n_threshold, 100, 100, skew = -0.5)

cA <- sum(A >= threshold); cB <- sum(B >= threshold)
pctB_skew_thresh <- cB / (cA + cB)

cat(sprintf("  P(A >= %d) = %.2f%%\n", threshold, cA / n_threshold * 100))
cat(sprintf("  P(B >= %d) = %.2f%%\n", threshold, cB / n_threshold * 100))
cat(sprintf("  Pct B hired = %.3f\n", pctB_skew_thresh))


# 1c. Kurtosis case (simulation)
A <- rscaledt(n_threshold, 100, 100, kurtosis = 3.2)
B <- rnorm(n_threshold, 100, 10)

cA <- sum(A >= threshold); cB <- sum(B >= threshold)
pctB_kurt_thresh <- cB / (cA + cB)

cat(sprintf("  P(A >= %d) = %.2f%%\n", threshold, cA / n_threshold * 100))
cat(sprintf("  P(B >= %d) = %.2f%%\n", threshold, cB / n_threshold * 100))
cat(sprintf("  Pct B hired = %.3f\n", pctB_kurt_thresh))


# Table 1
cat("\n\n--- TABLE 1: Threshold Hiring Summary ---\n")
cat("Moment       Group A    Group B    Pct B\n")
cat("--------     -------    -------    -----\n")
cat(sprintf("Variance     125        100        %.2f\n", pctB_var_thresh))
cat(sprintf("Skewness     0          -0.5       %.2f\n", pctB_skew_thresh))
cat(sprintf("Kurtosis     3.2        3.0        %.2f\n", pctB_kurt_thresh))


#############################################################
# PART 2: TOURNAMENT HIRING
#############################################################

total_per_group <- team_size + n_rounds  # 6010

results <- list()

for (moment_type in c("variance", "skewness", "kurtosis")) {

  pct_B <- numeric(n_reps)

  for (i in 1:n_reps) {

    # Generate abilities for both groups
    if (moment_type == "variance") {
      A <- rnorm(total_per_group, 100, sqrt(125))
      B <- rnorm(total_per_group, 100, sqrt(100))
    } else if (moment_type == "skewness") {
      A <- rskewnorm(total_per_group, 100, 100, skew = 0)
      B <- rskewnorm(total_per_group, 100, 100, skew = -0.5)
    } else {
      A <- rscaledt(total_per_group, 100, 100, kurtosis = 3.2)
      B <- rnorm(total_per_group, 100, 10)
    }

    # Make a table of all candidates
    candidates <- data.frame(
      ability = c(A, B),
      group = rep(c("A", "B"), each = total_per_group)
    )

    # Sort by ability
    candidates <- candidates[order(-candidates$ability), ]

    # Take the top 10
    top10 <- head(candidates, team_size)

    # Count how many are B
    pct_B[i] <- mean(top10$group == "B")
  }

  results[[moment_type]] <- pct_B

  cat(sprintf("\n%s: Mean Pct B = %.4f\n", toupper(moment_type), mean(pct_B)))

  # Distribution table
  for (p in seq(0, 1, by = 0.1)) {
    count <- sum(abs(pct_B - p) < 0.05)
    cat(sprintf("  %.1f: %5d (%6.2f%%)\n", p, count, count / n_reps * 100))
  }
  cat("\n")
}


# Table 2
cat("\n--- TABLE 2: Tournament Hiring Summary ---\n")
cat("Moment       Group A    Group B    Pct B\n")
cat("--------     -------    -------    -----\n")
cat(sprintf("Variance     125        100        %.3f\n", mean(results[["variance"]])))
cat(sprintf("Skewness     0          -0.5       %.3f\n", mean(results[["skewness"]])))
cat(sprintf("Kurtosis     3.2        3.0        %.3f\n", mean(results[["kurtosis"]])))
cat(sprintf("Note: %d MC replications of %d time periods each.\n", n_reps, n_rounds))
