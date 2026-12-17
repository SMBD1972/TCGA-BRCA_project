library(tidyverse)

analytic <- readRDS("data/processed/analytic.rds")

out_dir <- "reports/phase3"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

genes <- c(
  "ESR1_log2",
  "GATA3_log2",
  "FOXA1_log2",
  "MKI67_log2"
)

required_vars <- c(
  "patient",
  "age_years",
  "stage",
  "er_ihc",
  genes
)

stopifnot(all(required_vars %in% names(analytic)))

stopifnot(all(sapply(analytic[genes], is.numeric)))

cat("Number of rows:", nrow(analytic), "\n")

cat("Unique patients:",
    n_distinct(analytic$patient), "\n")

cat("Duplicated patient IDs:",
    sum(duplicated(analytic$patient)), "\n")

cat("Missing patient IDs:",
    sum(is.na(analytic$patient)), "\n")

stopifnot(!anyNA(analytic$patient))
stopifnot(all(nzchar(trimws(analytic$patient))))
stopifnot(!anyDuplicated(analytic$patient))

missing_summary <- tibble(
  variable = required_vars,
  n_missing = sapply(
    analytic[required_vars],
    function(x) sum(is.na(x))
  )
) %>%
  mutate(
    pct_missing = round(100 * n_missing / nrow(analytic), 2)
  )

print(missing_summary)



er_counts <- analytic %>%
  count(er_ihc, name = "n") %>%
  mutate(
    percent = round(100 * n / sum(n), 2)
  )

print(er_counts)

stage_counts <- analytic %>%
  count(stage, name = "n") %>%
  mutate(
    percent = round(100 * n / sum(n), 2)
  )

print(stage_counts)


expression_check <- tibble(
  gene = genes,
  
  n_finite = sapply(
    analytic[genes],
    function(x) sum(is.finite(x))
  ),
  
  n_infinite = sapply(
    analytic[genes],
    function(x) sum(is.infinite(x))
  ),
  
  n_nan = sapply(
    analytic[genes],
    function(x) sum(is.nan(x))
  ),
  
  n_negative = sapply(
    analytic[genes],
    function(x) sum(x < 0, na.rm = TRUE)
  )
)

print(expression_check)

stopifnot(all(expression_check$n_infinite == 0))
stopifnot(all(expression_check$n_nan == 0))
stopifnot(all(expression_check$n_negative == 0))


x <- analytic$ESR1_log2

point_estimates <- tibble(
  parameter = c(
    "Mean",
    "Median",
    "Variance",
    "Standard deviation"
  ),
  
  estimate = c(
    mean(x),
    median(x),
    var(x),
    sd(x)
  ),
  
  n = length(x)
)

print(point_estimates)


er_data <- analytic %>%
  filter(er_ihc %in% c("Positive", "Negative"))

stopifnot(nrow(er_data) > 0)

er_proportion <- tibble(
  parameter = "ER positive proportion",
  
  estimate = mean(er_data$er_ihc == "Positive"),
  
  n = nrow(er_data)
)

print(er_proportion)

point_estimates <- bind_rows(
  point_estimates,
  er_proportion
)

print(point_estimates)



estimates_by_er <- er_data %>%
  group_by(er_ihc) %>%
  summarise(
    n = n(),
    
    mean_esr1 = mean(ESR1_log2),
    
    median_esr1 = median(ESR1_log2),
    
    variance_esr1 = var(ESR1_log2),
    
    sd_esr1 = sd(ESR1_log2),
    
    .groups = "drop"
  )

print(estimates_by_er)

x_pos <- er_data %>%
  filter(er_ihc == "Positive") %>%
  pull(ESR1_log2)

x_neg <- er_data %>%
  filter(er_ihc == "Negative") %>%
  pull(ESR1_log2)

stopifnot(length(x_pos) > 1)
stopifnot(length(x_neg) > 1)

mean_difference <- tibble(
  comparison = "ER Positive - ER Negative",
  
  n_positive = length(x_pos),
  
  n_negative = length(x_neg),
  
  mean_positive = mean(x_pos),
  
  mean_negative = mean(x_neg),
  
  difference = mean(x_pos) - mean(x_neg)
)

print(mean_difference, width = Inf)



stopifnot(
  length(x_pos) + length(x_neg) == nrow(er_data)
)

stopifnot(
  er_proportion$estimate >= 0,
  er_proportion$estimate <= 1
)

stopifnot(
  isTRUE(all.equal(var(x), sd(x)^2))
)

stopifnot(
  all(is.finite(point_estimates$estimate))
)

stopifnot(
  is.finite(mean_difference$difference)
)



write_csv(
  point_estimates,
  file.path(out_dir, "point_estimates.csv")
)

write_csv(
  estimates_by_er,
  file.path(out_dir, "estimates_by_er.csv")
)

write_csv(
  mean_difference,
  file.path(out_dir, "mean_difference.csv")
)

cat("\nPoint estimation completed successfully.\n")

