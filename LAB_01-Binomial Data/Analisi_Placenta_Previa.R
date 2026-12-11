# Data from a previous study: 980 births with placenta previa, 437 females
# and 543 males.
# In the general population the rate of born female is 0.485
# Explore the data to see if the rate of female born with the mother with placenta previa
# is less than the rate in the general population

library(ggplot2)
library(tidyr)
library (dplyr)
library(knitr)

#binomial data

#prior beta(1,1) (uniform) -> posterior beta(438, 544)

theme_set(theme_minimal())

df1 <- data.frame(theta = seq(0.375, 0.525, 0.001))
a <- 438
b <- 544
df1$posterior <- dbeta(df1$theta, a, b)
df1$prior <- dbeta(df1$theta, 1, 1)
df1$likelihood <- dbinom(437, 980, df1$theta)
#normalize likelihood
df1$likelihood <- df1$likelihood / (sum(df1$likelihood * 0.001))

df1 <- df1 %>% pivot_longer(!theta, names_to = "Curve", values_to = "Density")


df2 <- data.frame(theta = seq(qbeta(0.025, a, b), qbeta(0.975, a, b), length.out = 100))

df2$posterior <- dbeta(df2$theta, a, b)

ggplot() +
  geom_area(data = df2, aes(theta, posterior, fill = "95% central interval")) +
  geom_line(data = df1, aes(theta, Density, colour = Curve, linetype = Curve),
            linewidth = 0.9) +
  geom_vline(xintercept = 0.488, linetype = "dotted", linewidth = 1.25) +
  labs(title = "Uniform prior -> Posterior is Beta(438,544)",
       x = expression(theta), y = "") +
  scale_y_continuous(expand = c(0, 0.1), breaks = NULL) +
  scale_fill_manual(values = "lightblue", labels = "95% Credence Interval") +
  scale_linetype_manual(values = c("solid", "dashed", "solid")) +
  theme(legend.position = "bottom", legend.title = element_blank())

#explore the posterior 

posterior_mean <- a / (a + b)
posterior_var <- (a * b) / (((a + b)^2) * (a + b + 1))
prior_mean <- 1 / 2
prior_var <- 1 / 12

summary_tab <- data.frame(
  Distribution = c("Prior Beta(1,1)", "Posterior Beta(438, 544)"),
  Mean = c(prior_mean, posterior_mean),
  SD = c(sqrt(prior_var), sqrt(posterior_var)),
  Lower_95 = c(qbeta(0.025, 1, 1), qbeta(0.025, a, b)),
  Upper_95 = c(qbeta(0.975, 1, 1), qbeta(0.975, a, b))
)

kable(summary_tab)

#posterior probability that theta (rate of female born under the condition) is < of
#the rate of the population 

pop_rate = 0.485

pbeta(0.485, a, b)


#### Sensitivity analysis ####

#explore the difference that emerge from using different priors
#fix the mean of the prior beta at 0.485(pop rate), explore the impact on the posterior
#as alpha + beta grow

alpha <- 437
beta <- 543

df_vis <- data.frame(
  theta = seq(0.375, 0.525, 0.001)
)

#posterior with uniform (Beta(1,1) prior), as seen before Beta(438, 544)
df_vis$posterior_uniform <- dbeta(df_vis$theta, alpha + 1, beta + 1)

#set the parameters for others prior

n <- c(2, 20, 200) #alpha + beta
prior_mean <- (0.485)

#function that takes number of prior observations (aplha + beta)
# prior rate of success (prior mean)
# alpha and beta
# dataframe with theta values
#return dataframe with prior and posterior values computed on theta

eval_posterior <- function(n, prior_mean, a, b, df){
  cbind(df, prior = dbeta(df$theta, prior_mean * n, n * (1 - prior_mean)),
            posterior = dbeta(df$theta, prior_mean * n + a, n * (1 - prior_mean) + b), n = n)
}

df3 <- lapply(n, eval_posterior, prior_mean, alpha, beta, df_vis) %>% do.call(rbind, args = .) %>%
 gather(key = grp, value = p, -c(theta, n), factor_key = T)
 # etichette per il grafico
df3$title <- factor(paste0("alpha/(alpha+beta)=0.485, alpha+beta=", df3$n))
levels(df3$grp) <- c("Posterior with unif prior", "Prior", "Posterior")

ggplot(data = df3) +
  geom_line(aes(theta, p, color = grp)) + 
  geom_vline(xintercept = prior_mean, linetype = "dotted") + 
  facet_wrap(~ title, ncol = 1) + 
  labs(x = "", y = "") +
  scale_y_continuous(breaks = NULL) +
  theme(legend.position = "bottom", legend.title = element_blank())
  
  
#### Inference Based on simulation ####

# beta binomial is a conjugate pair, posterior is in closed form
# it's possible to compute the posterior as done before and also to do direct simulation
# extract a sample of 10000 from the posterior obtain via unif prior (Beta(438, 544))

theta <- rbeta(10000, a, b)
phi <- theta / (1 - theta) #odds ratio

quantiles <- c(0.025, 0.975)
thetaq <- quantile(theta, quantiles)
phiq <- quantile(phi, quantiles)

df1 <- data.frame(phi, theta) %>% gather()
df2 <- data.frame(phi = phiq, theta = thetaq) %>% gather()

ggplot(data = df1, aes(value)) +
  geom_histogram(aes(y = after_stat(density)), fill = "white"
                 , col= "black",
                 bins = 30) +
  geom_density(col = 2, fill = 2, alpha = .2) +
  geom_vline(data = df2, aes(xintercept = value), linetype = "dotted", linewidth = 1.25) +
  facet_wrap(~key, ncol = 1, scales = "free") +
  labs(x = "", y = "") +
  scale_y_continuous(breaks = NULL)

