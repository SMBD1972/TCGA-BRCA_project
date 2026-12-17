
library(tidyverse)

analytic <- readRDS("data/processed/analytic.rds")

out_dir <- "reports/phase3"

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

required_vars <- c(
  "patient",
  "ESR1_log2",
  "er_ihc"
)

stopifnot(
  all(required_vars %in% names(analytic))
)

stopifnot(
  !anyNA(analytic$patient),
  !anyDuplicated(analytic$patient),
  all(nzchar(trimws(analytic$patient))),
  is.numeric(analytic$ESR1_log2),
  all(is.finite(analytic$ESR1_log2))
)



x <- analytic$ESR1_log2

er_data <- analytic %>%
  filter(er_ihc %in% c("Positive", "Negative"))

x_pos <- er_data %>%
  filter(er_ihc == "Positive") %>%
  pull(ESR1_log2)

x_neg <- er_data %>%
  filter(er_ihc == "Negative") %>%
  pull(ESR1_log2)

n <- length(x)
n_pos <- length(x_pos)
n_neg <- length(x_neg)
n_er <- nrow(er_data)

stopifnot(
  n > 1,
  n_pos > 1,
  n_neg > 1,
  n_pos + n_neg == n_er
)

cat("Overall sample size:", n, "\n")
cat("ER-positive sample size:", n_pos, "\n")
cat("ER-negative sample size:", n_neg, "\n")
cat("Known ER status:", n_er, "\n")



se_mean <- function(x) {
  
  stopifnot(
    is.numeric(x),
    length(x) > 1,
    all(is.finite(x))
  )
  
  sd(x) / sqrt(length(x))
}


se_overall <- se_mean(x)

se_pos <- se_mean(x_pos)

se_neg <- se_mean(x_neg)

cat("\nStandard errors of sample means:\n")

cat("Overall ESR1:", se_overall, "\n")

cat("ER Positive:", se_pos, "\n")

cat("ER Negative:", se_neg, "\n")

mean_se_table <- tibble(
  group = c(
    "Overall",
    "ER Positive",
    "ER Negative"
  ),
  
  n = c(
    n,
    n_pos,
    n_neg
  ),
  
  mean = c(
    mean(x),
    mean(x_pos),
    mean(x_neg)
  ),
  
  sd = c(
    sd(x),
    sd(x_pos),
    sd(x_neg)
  ),
  
  se = c(
    se_overall,
    se_pos,
    se_neg
  )
)

print(mean_se_table)



mean_diff <- mean(x_pos) - mean(x_neg)

se_diff <- sqrt(
  var(x_pos) / n_pos +
    var(x_neg) / n_neg
)

difference_se_table <- tibble(
  comparison = "ER Positive - ER Negative",
  
  n_positive = n_pos,
  
  n_negative = n_neg,
  
  estimate = mean_diff,
  
  se = se_diff
)

print(difference_se_table, width = Inf)


p_hat <- n_pos / n_er
se_prop <- sqrt(p_hat * (1 - p_hat) / n_er)

proportion_se_table <- tibble(
  parameter = "ER positive proportion",
  n = n_er,
  n_positive = n_pos,
  estimate = p_hat,
  se = se_prop
)

print(proportion_se_table)

stopifnot(
  isTRUE(all.equal(p_hat, mean(er_data$er_ihc == "Positive")))
)


successes <- n_er * p_hat
failures  <- n_er * (1 - p_hat)

normal_approx_ok <- successes >= 10 && failures >= 10

print(c(successes = successes, failures = failures))
print(normal_approx_ok)


standard_errors <- tibble(
  parameter = c("Overall mean ESR1",
                "Mean ESR1 - ER Positive",
                "Mean ESR1 - ER Negative",
                "Mean difference - Positive minus Negative",
                "ER positive proportion"),
  
  n = c(n, n_pos, n_neg, n_er, n_er),
  
  estimate = c(mean(x), mean(x_pos), mean(x_neg),
               mean_diff, p_hat),
  
  se = c(se_overall, se_pos, se_neg, se_diff, se_prop),
  
  method = c(rep("Sample SD / sqrt(n)", 3),
             "Welch independent samples",
             "Binomial plug-in SE")
)

print(standard_errors, width = Inf)




stopifnot(
  nrow(standard_errors) == 5,
  !anyDuplicated(standard_errors$parameter),
  all(is.finite(standard_errors$estimate)),
  all(is.finite(standard_errors$se)),
  all(standard_errors$se > 0),
  all(standard_errors$n > 1)
)

stopifnot(
  isTRUE(all.equal(se_overall^2, var(x) / n)),
  isTRUE(all.equal(se_pos^2, var(x_pos) / n_pos)),
  isTRUE(all.equal(se_neg^2, var(x_neg) / n_neg))
)

welch_se <- t.test(x_pos, x_neg, var.equal = FALSE)$stderr

stopifnot(isTRUE(all.equal(se_diff, unname(welch_se))))


write_csv(standard_errors, file.path(out_dir, "standard_errors.csv"))



set.seed(1405)

sizes <- c(10, 30, 100, 500)
reps <- 5000

sim <- tibble(n = rep(sizes, each = reps),
              sample_mean = NA_real_)

for (m in sizes) {
  sim$sample_mean[sim$n == m] <- replicate(reps,
                                           mean(sample(x, m, replace = TRUE)))
}

head(sim)
dim(sim)
table(sim$n)




sampling_se <- sim |>
  group_by(n) |>
  summarise(mean_sim = mean(sample_mean),
            se_empirical = sd(sample_mean))

sampling_se <- sampling_se |>
  mutate(se_theoretical = sd(x) / sqrt(n),
         relative_error = abs(se_empirical / se_theoretical - 1) * 100)

print(sampling_se)





stopifnot(nrow(sim) == length(sizes) * reps,
          all(table(sim$n) == reps),
          all(is.finite(sim$sample_mean)),
          all(sampling_se$se_empirical > 0))

write_csv(sampling_se, file.path(out_dir, "table_sampling_se.csv"))




p_sim <- ggplot(sim, aes(x = sample_mean)) +
  geom_histogram(binwidth = 0.06, fill = "steelblue",
                 color = "white") +
  geom_vline(xintercept = mean(x), color = "red",
             linetype = "dashed") +
  facet_wrap(~ n, scales = "free_y", labeller = label_both) +
  labs(title = "Sampling distribution of mean ESR1 expression",
       x = "Sample mean of ESR1, log2(TPM + 1)",
       y = "Frequency")

p_sim

ggsave("figures/fig9_sampling_distribution.png", p_sim,
       width = 8, height = 6, dpi = 300)







se_curve <- tibble(n = 10:500,
                   se = sd(x) / sqrt(n))
p_se <- ggplot(se_curve, aes(x = n)) +
  geom_line(aes(y = se), color = "red", linewidth = 1) +
  geom_point(data = sampling_se, aes(y = se_empirical),
             color = "steelblue", size = 3) +
  labs(title = "Standard error of mean ESR1 expression",
       subtitle = "Red line: theoretical SE, blue points: empirical SE",
       x = "Sample size", y = "Standard error")

p_se

ggsave("figures/fig10_standard_error.png", p_se,
       width = 6, height = 4, dpi = 300)


