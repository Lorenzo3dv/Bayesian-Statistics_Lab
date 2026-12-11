# 751 answers, 150 thinks the actions were non ethic
# we want to investigate the probability that a random adult judges as non ethic
# the action

library(ggplot2)
library(tidyverse)
library(kableExtra)
set.seed(2027)

#### Analysis of the effect of using different priors ####

y <- 150; n <- 751; S <- 10000

#different prior used

df_prior <- data.frame(
  theta = seq(0.1,0.999, 0.001)
)


df_prior$unif     <- dbeta(df_prior$theta, 1, 1)         # Beta(1,1): unif
df_prior$haldane  <- dbeta(df_prior$theta, 0.001, 0.001) # Beta(0.001,0.001): ~Haldane, 
df_prior$m09_n111 <- dbeta(df_prior$theta, 1, 0.11)      # media 0.9, alpha+beta = 1.11
df_prior$m09_n2   <- dbeta(df_prior$theta, 1.8, 0.2)     # media 0.9, alpha+beta = 2
df_prior$m09_n5   <- dbeta(df_prior$theta, 4.5, 0.5)     # media 0.9, alpha+beta = 5
df_prior$m09_n50  <- dbeta(df_prior$theta, 45, 5)        # media 0.9, alpha+beta = 50 (informative)

labels_prior <- c(
  unif     = "Beta(1, 1) - uniform",
  haldane  = "Beta(0.001, 0.001) - ~Haldane",
  m09_n111 = "Beta(1, 0.11) - mean 0.9, n = 1.11",
  m09_n2   = "Beta(1.8, 0.2) - mean 0.9, n = 2",
  m09_n5   = "Beta(4.5, 0.5) - mean 0.9, n = 5",
  m09_n50  = "Beta(45, 5) - mean 0.9, n = 50"
)

df_prior_long <- df_prior %>%
  pivot_longer(-theta, names_to = "prior", values_to = "density") %>%
  mutate(prior = factor(prior, levels = names(labels_prior), labels = labels_prior))

ggplot(df_prior_long, aes(theta, density, colour = prior)) +
  geom_line(linewidth = 0.9) +
  coord_cartesian(ylim = c(0, 12)) +
  scale_colour_brewer(palette = "Dark2") +
  labs(title = "Beta priors", subtitle = "n = alpha + beta (prior sample size)",
       x = expression(theta), y = "Density", colour = NULL) +
  theme_minimal() +
  theme(legend.position = "bottom") +
  guides(colour = guide_legend(ncol = 2))


# Priors to compare (n = alpha + beta = prior sample size)
priors <- tribble(
  ~name,                               ~a,    ~b,
  "Beta(1, 1) - uniform",               1,     1,
  "Beta(0.001, 0.001) - ~Haldane",      0.001, 0.001,
  "Beta(1, 0.11) - mean 0.9, n = 1.11", 1,     0.11,
  "Beta(1.8, 0.2) - mean 0.9, n = 2",   1.8,   0.2,
  "Beta(4.5, 0.5) - mean 0.9, n = 5",   4.5,   0.5,
  "Beta(45, 5) - mean 0.9, n = 50",     45,    5
) %>% mutate(name = factor(name, levels = name))

# 95% intervals from a vector of posterior draws:
# empirical quantiles, normal approximation, normal approximation on the logit scale
ci_methods <- function(th) {
  lg <- qlogis(th)
  tibble(
    method = c("Quantiles", "Normal approx.", "Normal on logit scale"),
    lower  = c(quantile(th, 0.025), mean(th) - 1.96 * sd(th),
               plogis(mean(lg) - 1.96 * sd(lg))),
    upper  = c(quantile(th, 0.975), mean(th) + 1.96 * sd(th),
               plogis(mean(lg) + 1.96 * sd(lg)))
  )
}

# Posterior draws: Beta(a + y, b + n - y)
draws <- priors %>%
  mutate(theta = map2(a, b, ~ rbeta(S, .x + y, .y + n - y))) %>%
  unnest(theta)

cis <- draws %>%
  group_by(name) %>%
  reframe(ci_methods(theta), .groups = "drop") %>%
  pivot_longer(c(lower, upper), names_to = "bound", values_to = "x")

# Reference: quantile-based 95% CI under the uniform-binomial model
ref <- quantile(rbeta(S, 1 + y, 1 + n - y), c(0.025, 0.975))

# Normalized likelihood = Beta(y + 1, n - y + 1)
grid <- tibble(theta = seq(0.13, 0.30, 0.0005),
               lik = dbeta(theta, y + 1, n - y + 1))

# One plot per prior, same x-axis for easy comparison
plot_prior <- function(pr, d = filter(draws, name == pr), ci = filter(cis, name == pr)) {
  ggplot(d, aes(theta)) +
    annotate("rect", xmin = ref[1], xmax = ref[2], ymin = -Inf, ymax = Inf,
             fill = "grey80", alpha = 0.5) +
    geom_histogram(aes(y = after_stat(density)), bins = 50,
                   fill = "lightblue", colour = "white") +
    geom_line(data = grid, aes(theta, lik, linetype = "Likelihood (normalized)"),
              linewidth = 0.9) +
    geom_vline(data = ci, aes(xintercept = x, colour = method), linewidth = 0.8) +
    coord_cartesian(xlim = c(0.13, 0.30)) +
    scale_colour_manual(values = c("Quantiles" = "#D55E00",
                                   "Normal approx." = "#0072B2",
                                   "Normal on logit scale" = "#009E73")) +
    labs(title = paste("Prior:", pr),
         subtitle = "Grey band: 95% CI under uniform prior (reference)",
         x = expression(theta), y = "Posterior density",
         colour = "95% CI", linetype = NULL) +
    theme_minimal() +
    theme(legend.position = "bottom", legend.box = "vertical")
}

# Show the plots one at a time
walk(levels(priors$name), ~ print(plot_prior(.x)))

# All priors side by side
plot_prior("All priors", d = draws, ci = cis) +
  facet_wrap(~ name, ncol = 2) +
  labs(title = "Posterior under different priors")

#recap table

# Prior moments (exact, Beta(a, b))
prior_tab <- priors %>%
  mutate(prior_mean = a / (a + b),
         prior_sd   = sqrt(a * b / ((a + b)^2 * (a + b + 1))))

# Posterior summaries from the 10000 draws (quantile-based 95% CI)
post_tab <- draws %>%
  group_by(name) %>%
  summarise(post_mean = mean(theta),
            post_sd   = sd(theta),
            lower     = quantile(theta, 0.025),
            upper     = quantile(theta, 0.975),
            width     = upper - lower)

summary_tab <- prior_tab %>%
  left_join(post_tab, by = "name") %>%
  transmute(Distribution = name,
            Mean = prior_mean, SD = prior_sd,
            `Mean ` = post_mean, `SD ` = post_sd,
            `95% CI` = sprintf("[%.3f, %.3f]", lower, upper),
            Width = width)

summary_tab %>%
  kbl(digits = 3, align = "lcccccc") %>%
  kable_classic(full_width = FALSE) %>%
  add_header_above(c("Prior" = 3, "Posterior" = 4))



#### Same analysis on a small sample, n = 5, only 1 with non ethic opinion ####
#new data
y <- 1; n <- 5

# Posterior draws: Beta(a + y, b + n - y)
draws <- priors %>%
  mutate(theta = map2(a, b, ~ rbeta(S, .x + y, .y + n - y))) %>%
  unnest(theta)

cis <- draws %>%
  group_by(name) %>%
  reframe(ci_methods(theta), .groups = "drop") %>%
  pivot_longer(c(lower, upper), names_to = "bound", values_to = "x")

# Reference: quantile-based 95% CI under the uniform-binomial model
ref <- quantile(rbeta(S, 1 + y, 1 + n - y), c(0.025, 0.975))

# Normalized likelihood = Beta(y + 1, n - y + 1)
grid <- tibble(theta = seq(0.001, 0.999, 0.001),
               lik = dbeta(theta, y + 1, n - y + 1))

# One plot per prior, same x-axis for easy comparison
plot_prior <- function(pr, d = filter(draws, name == pr), ci = filter(cis, name == pr)) {
  ggplot(d, aes(theta)) +
    annotate("rect", xmin = ref[1], xmax = ref[2], ymin = -Inf, ymax = Inf,
             fill = "grey80", alpha = 0.5) +
    geom_histogram(aes(y = after_stat(density)), bins = 50,
                   fill = "lightblue", colour = "white") +
    geom_line(data = grid, aes(theta, lik, linetype = "Likelihood (normalized)"),
              linewidth = 0.9) +
    geom_vline(data = ci, aes(xintercept = x, colour = method), linewidth = 0.8) +
    coord_cartesian(xlim = c(0, 1)) +
    scale_colour_manual(values = c("Quantiles" = "#D55E00",
                                   "Normal approx." = "#0072B2",
                                   "Normal on logit scale" = "#009E73")) +
    labs(title = paste("Prior:", pr),
         subtitle = "Grey band: 95% CI under uniform prior (reference)",
         x = expression(theta), y = "Posterior density",
         colour = "95% CI", linetype = NULL) +
    theme_minimal() +
    theme(legend.position = "bottom", legend.box = "vertical")
}

# Show the plots one at a time
walk(levels(priors$name), ~ print(plot_prior(.x)))

# All priors side by side
plot_prior("All priors", d = draws, ci = cis) +
  facet_wrap(~ name, ncol = 2) +
  labs(title = "Posterior under different priors")

#recap table

# Prior moments (exact, Beta(a, b))
prior_tab <- priors %>%
  mutate(prior_mean = a / (a + b),
         prior_sd   = sqrt(a * b / ((a + b)^2 * (a + b + 1))))

# Posterior summaries from the 10000 draws (quantile-based 95% CI)
post_tab <- draws %>%
  group_by(name) %>%
  summarise(post_mean = mean(theta),
            post_sd   = sd(theta),
            lower     = quantile(theta, 0.025),
            upper     = quantile(theta, 0.975),
            width     = upper - lower)

summary_tab <- prior_tab %>%
  left_join(post_tab, by = "name") %>%
  transmute(Distribution = name,
            Mean = prior_mean, SD = prior_sd,
            `Mean ` = post_mean, `SD ` = post_sd,
            `95% CI` = sprintf("[%.3f, %.3f]", lower, upper),
            Width = width)

summary_tab %>%
  kbl(digits = 3, align = "lcccccc") %>%
  kable_classic(full_width = FALSE) %>%
  add_header_above(c("Prior" = 3, "Posterior" = 4))


#rerun of the routine with new params




