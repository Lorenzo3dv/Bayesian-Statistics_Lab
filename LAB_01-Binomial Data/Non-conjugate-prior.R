# =============================================================================
# placenta previa, non-conjugate prior and inverse-CDF sampling
#
# Data: 980 births under placenta previa, 437 of them female.
# Model: y | theta ~ Binomial(n, theta), where theta = P(female birth).
#
# Prior: non-conjugate. It is a uniform background plus a triangular bump
# centred at 0.485 (the population proportion of female births).
# Since the posterior has no closed form, it is evaluated on a grid
# (grid approximation): p(theta | y) is proportional to p(y | theta) p(theta).
#
# Inference on theta uses an indirect sampling method, namely sampling
# from the inverse of the CDF:
#   1. compute the discrete posterior CDF F on the grid;
#   2. draw u ~ Uniform(0, 1);
#   3. take theta = F^{-1}(u), the first grid point with F(theta) >= u.
# The draws are then used to summarise the posterior (mean, sd, 95% CI).
# =============================================================================

library(tidyverse)
library(gridExtra)
library(kableExtra)
set.seed(2026)

a <- 438
b <- 544
df1 <- data.frame(
  theta = seq(0.1, 1, 0.001)
)

# posterior if we use prior beta(1,1) (Unif)

df1$posterior_unif <- dbeta(df1$theta, a, b)

# non conjugate prior

tri   <- pmax(0, 1 - abs(df1$theta - 0.485) / 0.1)
prior_unnorm <- (1 + 10 * tri)
df1$prior_norm <- prior_unnorm / sum(prior_unnorm)

#compute the posterior

df1$likelihood <- dbeta(df1$theta, a, b)
df1$posterior_nonconj <- df1$likelihood * df1$prior_norm #non normalized posterior
df1$posterior_nonconj <- df1$posterior_nonconj / sum(df1$posterior_nonconj) # normlized posterior from non conjiugate prior

#visualization

delta <- 0.001  # grid step

# Everything on the density scale
df_plot <- df1 %>%
  transmute(theta,
            `Prior (non-conjugate)`          = prior_norm / delta,
            `Likelihood (normalized)`        = likelihood,
            `Posterior, uniform prior`       = posterior_unif,
            `Posterior, non-conjugate prior` = posterior_nonconj / delta) %>%
  pivot_longer(-theta, names_to = "curve", values_to = "density") %>%
  mutate(curve = factor(curve, levels = unique(curve)))

cols <- c("Prior (non-conjugate)"          = "#E69F00",
          "Likelihood (normalized)"        = "black",
          "Posterior, uniform prior"       = "#0072B2",
          "Posterior, non-conjugate prior" = "#D55E00")
ltys <- c("solid", "dotted", "dashed", "solid")

df_plot %>%
  mutate(panel = case_when(
    curve == "Prior (non-conjugate)"   ~ "Prior",
    curve == "Likelihood (normalized)" ~ "Likelihood",
    TRUE                               ~ "Posteriors"
  ),
  panel = factor(panel, levels = c("Prior", "Likelihood", "Posteriors"))) %>%
  ggplot(aes(theta, density, colour = curve, linetype = curve)) +
  geom_line(linewidth = 0.9) +
  geom_vline(xintercept = 0.485, linetype = "dashed", colour = "grey50") +
  facet_wrap(~panel, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = cols) +
  scale_linetype_manual(values = c("Prior (non-conjugate)"          = "solid",
                                   "Likelihood (normalized)"        = "solid",
                                   "Posterior, uniform prior"       = "dashed",
                                   "Posterior, non-conjugate prior" = "solid")) +
  coord_cartesian(xlim = c(0.3, 0.65)) +
  labs(title = "Prior, likelihood and posteriors",
       subtitle = "Dashed vertical line: population proportion 0.485",
       x = expression(theta), y = "Density", colour = NULL, linetype = NULL) +
  theme_minimal() + theme(legend.position = "bottom") +
  guides(colour = guide_legend(nrow = 2))


ggplot(df_plot %>% filter(curve != "Prior (non-conjugate)"),
       aes(theta, density, colour = curve, linetype = curve)) +
  geom_line(linewidth = 0.9) +
  geom_vline(xintercept = 0.485, linetype = "dashed", colour = "grey50") +
  scale_colour_manual(values = cols) +
  scale_linetype_manual(values = setNames(ltys[2:4], names(cols)[2:4])) +
  coord_cartesian(xlim = c(0.38, 0.52)) +
  labs(title = "Posterior: uniform vs non-conjugate prior",
       x = expression(theta), y = "Density", colour = NULL, linetype = NULL) +
  theme_minimal() + theme(legend.position = "bottom")

#### Indirect simuluation for inference on theta ####

df1$cdf_posterior = cumsum(df1$posterior_nonconj)
n <- 10000 #size of sampling

r <- runif(n)

theta_sample <- df1$theta[findInterval(r, df1$cdf_posterior) + 1]

# p1: non-conjugate posterior on the grid
p1 <- ggplot(df1) +
  geom_line(aes(theta, posterior_nonconj)) +
  coord_cartesian(xlim = c(0.35, 0.6)) +
  labs(title = "Non-conjugate posterior", x = "", y = "") +
  scale_y_continuous(breaks = NULL)

# p2: posterior cdf on the grid
p2 <- ggplot(df1) +
  geom_line(aes(theta, cdf_posterior)) +
  coord_cartesian(xlim = c(0.35, 0.6)) +
  labs(title = "Posterior cdf", x = "", y = "") +
  scale_y_continuous(breaks = NULL)

# p3: histogram of the inverse-cdf draws
p3 <- ggplot() +
  geom_histogram(aes(theta_sample, y = after_stat(density)), binwidth = 0.003) +
  geom_line(aes(theta_sample, y = after_stat(density)),
            stat = "bin", binwidth = 0.003, colour = "red") +
  coord_cartesian(xlim = c(0.35, 0.6)) +
  labs(title = "Histogram of posterior samples", x = expression(theta), y = "") +
  scale_y_continuous(breaks = NULL)

grid.arrange(p1, p2, p3)


# Grid quantities (discrete posterior)
th <- df1$theta; po <- df1$posterior_nonconj; cdf <- df1$cdf_posterior
grid_mean <- sum(th * po)
grid_sd   <- sqrt(sum((th - grid_mean)^2 * po))
grid_q    <- th[findInterval(c(0.025, 0.975), cdf) + 1]
grid_p    <- sum(po[th < 0.485])

summary_tab <- tibble(
  Quantity = c("Mean", "SD", "95% CI lower", "95% CI upper", "P(theta < 0.485 | y)"),
  `Inverse-cdf sampling` = c(mean(theta_sample), sd(theta_sample),
                             quantile(theta_sample, c(0.025, 0.975)),
                             mean(theta_sample < 0.485)),
  `Grid (non-conjugate)` = c(grid_mean, grid_sd, grid_q, grid_p),
  `Uniform prior (exact)` = c(a / (a + b),
                              sqrt(a * b / ((a + b)^2 * (a + b + 1))),
                              qbeta(c(0.025, 0.975), a, b),
                              pbeta(0.485, a, b))
)

summary_tab %>%
  kbl(digits = 4, align = "lccc") %>%
  kable_classic(full_width = FALSE) %>%
  add_header_above(c(" " = 1, "Non-conjugate prior" = 2, "Reference" = 1))




