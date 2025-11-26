library(tidyverse)
library(habtools)
library(Rvcg)
library(brms)
library(tidybayes)
library(cowplot)
library(loo)

# Load data
full_data <- read.csv("complexity_cognition_BM_EE.csv", header = TRUE)
mesh_data <- read.csv("mesh_data.csv", header = TRUE)

for (i in 1:length(full_data$Fish_ID)) {
  full_data$height_range_1m[i] <- mesh_data$height_range[mesh_data$ID == full_data$Fish_ID[i] & mesh_data$area == "1m"]
  full_data$rugosity_1m[i] <- mesh_data$rugosity[mesh_data$ID == full_data$Fish_ID[i] & mesh_data$area == "1m"]
  full_data$surface_area_1m[i] <- mesh_data$surface_area[mesh_data$ID == full_data$Fish_ID[i] & mesh_data$area == "1m"]
  full_data$planar_area_1m[i] <- mesh_data$planar_area[mesh_data$ID == full_data$Fish_ID[i] & mesh_data$area == "1m"]
  full_data$height_range_station[i] <- mesh_data$height_range[mesh_data$ID == full_data$Fish_ID[i] & mesh_data$area == "station"]
  full_data$rugosity_station[i] <- mesh_data$rugosity[mesh_data$ID == full_data$Fish_ID[i] & mesh_data$area == "station"]
  full_data$surface_area_station[i] <- mesh_data$surface_area[mesh_data$ID == full_data$Fish_ID[i] & mesh_data$area == "station"]
  full_data$planar_area_station[i] <- mesh_data$planar_area[mesh_data$ID == full_data$Fish_ID[i] & mesh_data$area == "station"]
}

#### Raw data exploration
# Site differences
par(mfrow = c(3,2))
boxplot(Station_richness~Site, data = full_data) # higher in WF
boxplot(Station_abundance~Site, data = full_data)
boxplot(Client_richness~Site, data = full_data)
boxplot(Cleans_total~Site, data = full_data)
boxplot(rugosity_station~Site, data = full_data) # higher in WF
boxplot(rugosity_1m~Site, data = full_data) # higher in WF

# Structural complexity and diversity
par(mfrow = c(1,1))
hist(full_data$Station_richness)
shapiro.test(full_data$Station_richness)
hist(full_data$rugosity_station)
shapiro.test(full_data$rugosity_station)
plot(full_data$rugosity_1m, full_data$Station_abundance)
plot(full_data$rugosity_1m, full_data$Station_richness)
plot(full_data$rugosity_station, full_data$Station_richness)
cor.test(full_data$Station_richness, full_data$rugosity_station) # no correlation

# Structural complexity and cleaning interactions
plot(full_data$rugosity_1m, full_data$Cleans_total)
plot(full_data$rugosity_1m, full_data$Client_richness) # little correlation

# Complexity and biological market test
par(mfrow = c(2,2))
boxplot(rugosity_1m ~ Learned, data = full_data)
boxplot(rugosity_station ~ Learned, data = full_data)
plot(full_data$rugosity_1m, full_data$Trials_taken)
plot(full_data$rugosity_station, full_data$Trials_taken)
  # learned/less trials taken with higher station rugosity

boxplot(Station_richness ~ Learned, data = full_data)
boxplot(Client_richness ~ Learned, data = full_data)
plot(full_data$Station_richness, full_data$Trials_taken)
plot(full_data$Client_richness, full_data$Trials_taken)

# Goby number and biological market test
par(mfrow = c(1,2))
boxplot(Goby_num ~ Learned, data = full_data)
plot(full_data$Goby_num, full_data$Trials_taken)

# Other variables and biological market test
par(mfrow = c(2,2))
boxplot(Size_mm ~ Learned, data = full_data)
plot(full_data$Size_mm, full_data$Trials_taken)
boxplot(Depth ~ Learned, data = full_data)
boxplot(Cleans_total ~ Learned, data = full_data)

#### BAYESIAN MODELLING ###

### Does complexity predict social cognition? (BM task)
# Hurdle poisson with non-learners as trials_taken 0
full_data2 <- full_data
full_data2$Trials_taken <- full_data2$Trials_taken %>% replace_na(0)

priors <- c(
  # Poisson count part (non-zero counts)
  set_prior("normal(0, 1)", class = "b", dpar = "mu"),  # predictors for expected count
  set_prior("normal(0, 1.5)", class = "Intercept", dpar = "mu"),
  
  # Hurdle part (zero vs. non-zero)
  set_prior("normal(0, 1)", class = "b", dpar = "hu"),  # hu = hurdle probability
  set_prior("normal(0, 1.5)", class = "Intercept", dpar = "hu")
)

fit1 <- brm(
  bf((Trials_taken/10) ~ Station_richness + rugosity_station + Site,
     hu ~ Station_richness + rugosity_station + Site),
  family = hurdle_poisson(),
  data = full_data2,
  prior = priors,
  iter = 5000, warmup = 1000, cores = 4, chains = 4
)
summary(fit1)

fit2 <- brm(
  bf((Trials_taken/10) ~ Station_richness + rugosity_station, #drop site
     hu ~ Station_richness + rugosity_station),
  family = hurdle_poisson(),
  data = full_data2,
  prior = priors,
  iter = 5000, warmup = 1000, cores = 4, chains = 4
)

loo(fit1, fit2) #site does not alter predictive power, kept for ecological relevance

# Model checks
# check plots
pp_check(fit1, ndraws = 100) # looks okay
plot(fit1, ask = FALSE)
bayes_R2(fit1)

# check for influential data points
loo <- loo(fit1)
pareto_k_ids(loo, threshold = .7)

# plot draws vs fitted
# fitted values (posterior mean of epred)
fitted_vals <- fitted(fit1, summary = TRUE)[, "Estimate"]

# posterior draws of epred for each observation
epred_draws <- posterior_epred(fit1) %>%
  as.data.frame()

# convert to tidy format
tidy_epred <- epred_draws %>%
  pivot_longer(cols = everything(),
               names_to = "obs",
               values_to = "epred") %>%
  mutate(obs = as.integer(gsub("V", "", obs)),
         fitted = fitted_vals[obs])

# plot draws vs fitted
ggplot(tidy_epred, aes(x = fitted, y = epred)) +
  geom_point(alpha = 0.2) +
  geom_abline(slope = 1, intercept = 0, colour = "blue") +
  theme_minimal() +
  labs(x = "Fitted values (posterior mean epred)",
       y = "Posterior draws of epred") # looks good

# Hurdle-poisson model predictions
summary(fit1)

# Extract posterior samples
post <- posterior_samples(fit1)

# Calculate proportion of samples where effect is negative (<0)
mean(post$b_rugosity_station < 0)
mean(post$b_Station_richness < 0)
mean(post$b_SiteWater_Factory < 0)

mean(post$b_hu_rugosity_station < 0)
mean(post$b_hu_Station_richness < 0)
mean(post$b_hu_SiteWater_Factory < 0)
    # rugosity reduces probability of 0 (i.e. not learning)

# Plot hurdle-poisson model predictions
zeros <- full_data %>%
  filter(is.na(Trials_taken))

plot_theme <-
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(), 
        legend.position = "none",
        axis.line = element_line(colour = "black"),
        text = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        axis.text = element_text(size = 10),
        strip.background = element_blank(), 
        strip.text = element_text(size = 10))

# Plots
# Social complexity
new_data <- data.frame(
  rugosity_station = mean(full_data$rugosity_station),
  Station_richness = rep(min(full_data$Station_richness):max(full_data$Station_richness), each = 2),
  Site = rep(unique(full_data$Site), times = 2)
)

draws <- fit1 %>%
  epred_draws(newdata = new_data, 
              re_formula = NULL, 
              dpar = c("mu", "hu"))
draws$mu <- draws$mu*10
draws$hu <- 1-draws$hu

g1 <- ggplot(aes(x = Station_richness, y = Trials_taken), data = full_data) +
  geom_point() +
  stat_lineribbon(aes(y = mu), data = draws, .width = c(.95, .80, .50), alpha = .5) +
  scale_fill_brewer(palette = "Oranges") +
  scale_x_continuous(name = "Local species richness") +
  scale_y_continuous(name = "Predicted trials taken to learn",
                     breaks = c(0, 25, 50, 75, 100)) +
  facet_wrap(~ Site, 
             labeller = labeller(Site = 
                                   c("Carmabi" = "Carmabi Reef",
                                     "Water_Factory" = "Water Factory Reef"))) +
  plot_theme

g2 <- ggplot() +
  #geom_point(aes(x = Station_richness, y = 0.15), data = zeros) +
  stat_lineribbon(aes(x = Station_richness, y = hu), data = draws, .width = c(.95, .80, .50), alpha = .5) +
  scale_fill_brewer(palette = "Oranges") +
  scale_x_continuous(name = "Local species richness") +
  scale_y_continuous(name = "Predicted probability of learning",
                     breaks = c(0, 0.25, 0.50, 0.75, 1.00),
                     limits = c(0,1)) +
  plot_theme

# Structural complexity
new_data <- data.frame(
  Station_richness = 20,
  rugosity_station = seq(from = min(full_data$rugosity_station), to = max(full_data$rugosity_station), length.out = 100),
  Site = rep(unique(full_data$Site), each = 100)
)

draws <- fit1 %>%
  epred_draws(newdata = new_data, 
              re_formula = NULL, 
              dpar = c("mu", "hu"))
draws$mu <- draws$mu*10
draws$hu <- 1-draws$hu

g3 <- ggplot(aes(x = rugosity_station, y = Trials_taken), data = full_data) +
  geom_point() +
  stat_lineribbon(aes(y = mu), data = draws, .width = c(.95, .80, .50), alpha = .5) +
  scale_fill_brewer(palette = "Oranges") +
  scale_x_continuous(name = "Cleaning station rugosity") +
  scale_y_continuous(name = "Predicted trials taken to learn",
                     breaks = c(0, 25, 50, 75, 100, 125)) +
  facet_wrap(~ Site, 
             labeller = labeller(Site = 
                                   c("Carmabi" = "",
                                     "Water_Factory" = ""))) +
  plot_theme

g4 <- ggplot() +
  #geom_point(aes(x = rugosity_station, y = 0.15), data = zeros) +
  stat_lineribbon(aes(x = rugosity_station, y = hu), data = draws, .width = c(.95, .80, .50), alpha = .5) +
  scale_fill_brewer(palette = "Oranges") +
  scale_x_continuous(name = "Cleaning station rugosity") +
  scale_y_continuous(name = NULL,
                     breaks = c(0, 0.25, 0.50, 0.75, 1.00),
                     limits = c(0,1)) +
  plot_theme

# Figures 4 and 5
plot_grid(g1, g3, ncol = 1, labels = c('a', 'b'), label_size = 12)
plot_grid(g2, g4, ncol = 2, labels = c('a', 'b'), label_size = 12)

### Does complexity predict spatial cognition? (detour task)
# Load detour data
detour <- read.csv("complexity_cognition_detour_EE.csv", header = TRUE)
detour <- detour %>%
  left_join(full_data) %>%
  select(c(Fish_ID, Trial_num, Solution_time_s, Motivation_s, Site, Batch, Size_mm, Station_richness, rugosity_station, rugosity_1m, Trials_taken))

# Raw data exploration
# Site differences
par(mfrow = c(3,2))
boxplot(Solution_time_s~Site, data = detour) # higher in WF
boxplot(Station_abundance~Site, data = detour)
boxplot(Station_richness~Site, data = detour)
boxplot(Cleans_total~Site, data = detour)
boxplot(rugosity_station~Site, data = detour) # higher in WF
boxplot(rugosity_1m~Site, data = detour) # higher in WF

par(mfrow = c(2,2))
plot(detour$Solution_time_s, detour$Size_mm)
plot(detour$Motivation_s, detour$Size_mm)

# Hurdle-gamma model with non-solvers as Solution_time_s = 0
detour2 <- detour
detour2$Solution_time_s <- detour2$Solution_time_s %>% replace_na(0)

priors <- c(
  # Priors for the gamma (non-zero) part
  prior(normal(0, 5), class = "b"),              # regression coefficients
  prior(normal(0, 5), class = "Intercept"),      # intercept for gamma part
  prior(gamma(2, 0.1), class = "shape"),         # shape parameter (positive)
  
  # Priors for the hurdle (zero vs. non-zero) part
  prior(normal(0, 2), class = "b", dpar = "hu"),         # coefficients for hurdle
  prior(normal(0, 2), class = "Intercept", dpar = "hu")  # intercept for hurdle
)

fit1 <- brm(
  bf(Solution_time_s ~ Station_richness + rugosity_station + Site + (1 | Fish_ID),
     hu ~ Station_richness + rugosity_station + Site + (1 | Fish_ID)),
  family = hurdle_gamma(),
  data = detour2,
  prior = priors,
  iter = 5000, warmup = 1000, cores = 4, chains = 4,
  control=list(adapt_delta=0.95),
  save_pars = save_pars(all = TRUE)
)

# check for influential data points
loo <- loo(fit1)
pareto_k_ids(loo, threshold = .7)
detour[pareto_k_ids(loo, threshold = 0.7), ] # no patterns in influential points

fit2 <- brm(
  bf(Solution_time_s ~ Station_richness + rugosity_station + (1 | Fish_ID),
     hu ~ Station_richness + rugosity_station + (1 | Fish_ID)),
  family = hurdle_gamma(),
  data = detour2,
  prior = priors,
  iter = 5000, warmup = 1000, cores = 4, chains = 4,
  control=list(adapt_delta=0.95),
  save_pars = save_pars(all = TRUE)
)

loo <- loo(fit1, moment_match = TRUE)
loo2 <- loo(fit2, moment_match = TRUE)
loo_compare(loo, loo2) #site does not alter predictive power, kept for ecological relevance

# Model checks
# check plots
pp_check(fit1, ndraws = 100) # looks okay
plot(fit1, ask = FALSE)
bayes_R2(fit1)

# plot draws vs fitted
# fitted values (posterior mean of epred)
fitted_vals <- posterior_predict(fit1, summary = TRUE)[, "Estimate"]

# posterior draws of epred for each observation
epred_draws <- posterior_epred(fit1) %>%
  as.data.frame()

# convert to tidy format
tidy_epred <- epred_draws %>%
  pivot_longer(cols = everything(),
               names_to = "obs",
               values_to = "epred") %>%
  mutate(obs = as.integer(gsub("V", "", obs)),
         fitted = fitted_vals[obs])

# plot draws vs fitted
ggplot(tidy_epred, aes(x = fitted, y = epred)) +
  geom_point(alpha = 0.2) +
  geom_abline(slope = 1, intercept = 0, colour = "blue") +
  theme_minimal() +
  labs(x = "Fitted values (posterior mean epred)",
       y = "Posterior draws of epred")

# posterior predictive samples
yrep <- posterior_predict(fit1)

# Calculate residuals: observed - predicted
residuals <- detour$Solution_time_s - apply(yrep, 2, median)
plot(fitted(fit1)[, "Estimate"], residuals)
abline(h = 0, col = "blue")
plot(detour$Station_richness, residuals)
plot(detour$rugosity_station, residuals)
    # variance increases with mean, but this is expected with gamma

# Check zero vs non-zero prediction
# Extract predicted hurdle probabilities (zero probability)
pred_hu <- posterior_linpred(fit1, dpar = "hu", transform = TRUE)

# Median predicted zero probability per observation
pred_zero_prob <- apply(pred_hu, 2, median)

# Observed zeros indicator
observed_zero <- detour$Solution_time_s == 0

# Plot predicted zero probability vs. observed zero
plot(pred_zero_prob, observed_zero + rnorm(length(observed_zero), 0, 0.05),
     xlab = "Predicted zero probability",
     ylab = "Observed zero (jittered)",
     pch = 20) 
        # looks okay

# Hurdle-gamma model predictions
summary(fit1)

# Extract posterior samples
post <- posterior_samples(fit1)

# Calculate proportion of samples where effect is negative (<0)
mean(post$b_rugosity_station < 0)
mean(post$b_Station_richness < 0)
mean(post$b_SiteWater_Factory < 0)

mean(post$b_hu_rugosity_station < 0)
mean(post$b_hu_Station_richness < 0)
mean(post$b_hu_SiteWater_Factory < 0)

# Plot hurdle-gamma model predictions
plot_theme <-
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(), 
        legend.position = "none",
        axis.line = element_line(colour = "black"),
        text = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        axis.text = element_text(size = 10),
        strip.background = element_blank(), 
        strip.text = element_text(size = 10))

# Predict non-zero part
# Social complexity
new_data <- data.frame(
  rugosity_station = mean(detour$rugosity_station),
  Station_richness = rep(min(detour$Station_richness):max(detour$Station_richness), each = 2),
  Site = rep(unique(detour$Site), times = 2)
)

draws <- fit1 %>%
  epred_draws(newdata = new_data, 
              re_formula = NA, 
              dpar = c("mu", "hu"))
draws$hu <- 1-draws$hu

g1 <- ggplot(aes(x = Station_richness, y = Solution_time_s), data = detour) +
  geom_point() +
  stat_lineribbon(aes(y = mu), data = draws, .width = c(.95, .80, .50), alpha = .5) +
  scale_fill_brewer(palette = "Blues") +
  scale_x_continuous(name = "Local species richness") +
  scale_y_continuous(name = "Predicted solution time (s)") +
  facet_wrap(~ Site, 
             labeller = labeller(Site = 
                                   c("Carmabi" = "",
                                     "Water_Factory" = ""))) +
  plot_theme

g2 <- ggplot() +
  #geom_point(aes(x = Station_richness, y = 0.15), data = zeros) +
  stat_lineribbon(aes(x = Station_richness, y = hu), data = draws, .width = c(.95, .80, .50), alpha = .5) +
  scale_fill_brewer(palette = "Blues") +
  scale_x_continuous(name = "Local species richness") +
  scale_y_continuous(name = NULL,
                     breaks = c(0, 0.25, 0.50, 0.75, 1.00),
                     limits = c(0, 1)) +
  plot_theme

# Structural complexity
new_data <- data.frame(
  Station_richness = 20,
  rugosity_station = seq(from = min(detour$rugosity_station), to = max(detour$rugosity_station), length.out = 100),
  Site = rep(unique(detour$Site), each = 100)
)

draws <- fit1 %>%
  epred_draws(newdata = new_data, 
              re_formula = NA, 
              dpar = c("mu", "hu"))
draws$hu <- 1-draws$hu

g3 <- ggplot(aes(x = rugosity_station, y = Solution_time_s), data = detour) +
  geom_point() +
  stat_lineribbon(aes(y = mu), data = draws, .width = c(.95, .80, .50), alpha = .5) +
  scale_fill_brewer(palette = "Blues") +
  scale_x_continuous(name = "Cleaning station rugosity") +
  scale_y_continuous(name = "Predicted solution time (s)") +
  facet_wrap(~ Site, 
             labeller = labeller(Site = 
                                   c("Carmabi" = "Carmabi Reef",
                                     "Water_Factory" = "Water Factory Reef"))) +
  plot_theme

g4 <- ggplot() +
  #geom_point(aes(x = rugosity_station, y = 0.15), data = zeros) +
  stat_lineribbon(aes(x = rugosity_station, y = hu), data = draws, .width = c(.95, .80, .50), alpha = .5) +
  scale_fill_brewer(palette = "Blues") +
  scale_x_continuous(name = "Cleaning station rugosity") +
  scale_y_continuous(name = "Predicted probability of solution",
                     breaks = c(0, 0.25, 0.50, 0.75, 1.00),
                     limits = c(0, 1)) +
  plot_theme

# Figures 1 and 2
plot_grid(g3, g1, ncol = 1, labels = c('a', 'b'), label_size = 12)
plot_grid(g4, g2, ncol = 2, labels = c('a', 'b'), label_size = 12)

### Test of general intelligence
solved_X <- !is.na(detour$Solution_time_s)
solved_Y <- !is.na(detour$Trials_taken)

table(solved_X, solved_Y)
chisq.test(table(solved_X, solved_Y)) # association of solvability

solved_X <- detour %>%
  group_by(Fish_ID) %>%
  summarise(
    solved_any = any(!is.na(Solution_time_s))  # TRUE if any non-NA time
  )
solved_X <- solved_X$solved_any
solved_Y <- !is.na(full_data$Trials_taken)

table(solved_X, solved_Y)
chisq.test(table(solved_X, solved_Y), simulate.p.value = TRUE) # association of solvability taking repeats into account

complete <- subset(detour, !is.na(Solution_time_s) & !is.na(Trials_taken))
cor.test(complete$Solution_time_s, complete$Trials_taken, method = "spearman", exact = FALSE)

# Plot detour vs bm
ggplot(aes(x = Trials_taken, y = Solution_time_s), data = detour) +
  geom_point() +
  geom_abline() +
  scale_x_continuous(name = "Trials taken to learn") +
  scale_y_continuous(name = "Predicted solution time (s)") +
  plot_theme

### How does social and structural complexity affect motivation?
# Hurdle-gamma model with non-movers as Motivation_s = 0
detour2$Motivation_s <- detour2$Motivation_s %>% replace_na(0)

priors <- c(
  # Priors for the gamma (non-zero) part
  prior(normal(0, 5), class = "b"),              # regression coefficients
  prior(normal(0, 5), class = "Intercept"),      # intercept for gamma part
  prior(gamma(2, 0.1), class = "shape"),         # shape parameter (positive)
  
  # Priors for the hurdle (zero vs. non-zero) part
  prior(normal(0, 2), class = "b", dpar = "hu"),         # coefficients for hurdle
  prior(normal(0, 2), class = "Intercept", dpar = "hu")  # intercept for hurdle
)

hurdle_gammaM <- brm(
  bf(Motivation_s ~ Station_richness + rugosity_station + Site + (1 | Fish_ID),
     hu ~ Station_richness + rugosity_station + Site + (1 | Fish_ID)),
  family = hurdle_gamma(),
  data = detour2,
  prior = priors,
  iter = 5000, warmup = 1000, cores = 4, chains = 4,
  control = list(adapt_delta = 0.95),
  save_pars = save_pars(all = TRUE)
)

# check for influential data points
loo <- loo(hurdle_gammaM, moment_match = TRUE)
pareto_k_ids(loo, threshold = .7)
detour[pareto_k_ids(loo, threshold = 0.7), ] # no patterns in influential points

# Model checks
# check plots
pp_check(hurdle_gammaM, ndraws = 100) # looks okay
plot(hurdle_gammaM, ask = FALSE)
bayes_R2(hurdle_gammaM)

# plot draws vs fitted
# fitted values (posterior mean of epred)
fitted_vals <- posterior_predict(hurdle_gammaM, summary = TRUE)[, "Estimate"]

# posterior draws of epred for each observation
epred_draws <- posterior_epred(hurdle_gammaM) %>%
  as.data.frame()

# convert to tidy format
tidy_epred <- epred_draws %>%
  pivot_longer(cols = everything(),
               names_to = "obs",
               values_to = "epred") %>%
  mutate(obs = as.integer(gsub("V", "", obs)),
         fitted = fitted_vals[obs])

# plot draws vs fitted
ggplot(tidy_epred, aes(x = fitted, y = epred)) +
  geom_point(alpha = 0.2) +
  geom_abline(slope = 1, intercept = 0, colour = "blue") +
  theme_minimal() +
  labs(x = "Fitted values (posterior mean epred)",
       y = "Posterior draws of epred")

# posterior predictive samples
yrep <- posterior_predict(hurdle_gammaM)

# Calculate residuals: observed - predicted
residuals <- detour$Motivation_s - apply(yrep, 2, median)
plot(fitted(hurdle_gammaM)[, "Estimate"], residuals)
abline(h = 0, col = "blue")
plot(detour$Station_richness, residuals)
plot(detour$rugosity_station, residuals)

# Check zero vs non-zero prediction
# Extract predicted hurdle probabilities (zero probability)
pred_hu <- posterior_linpred(hurdle_gammaM, dpar = "hu", transform = TRUE)

# Median predicted zero probability per observation
pred_zero_prob <- apply(pred_hu, 2, median)

# Observed zeros indicator
observed_zero <- detour$Motivation_s == 0

# Plot predicted zero probability vs. observed zero
plot(pred_zero_prob, observed_zero + rnorm(length(observed_zero), 0, 0.05),
     xlab = "Predicted zero probability",
     ylab = "Observed zero (jittered)",
     pch = 20) 

# Hurdle-gamma model predictions
summary(hurdle_gammaM)

# Extract posterior samples
post <- posterior_samples(hurdle_gammaM)

# Calculate proportion of samples where effect is negative (<0)
mean(post$b_rugosity_station < 0)
mean(post$b_Station_richness < 0)
mean(post$b_SiteWater_Factory < 0)

mean(post$b_hu_rugosity_station < 0)
mean(post$b_hu_Station_richness < 0)
mean(post$b_hu_SiteWater_Factory < 0)

# Plot motivation hurdle-gamma model predictions
plot_theme <-
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(), 
        legend.position = "none",
        axis.line = element_line(colour = "black"),
        text = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        axis.text = element_text(size = 10),
        strip.background = element_blank(), 
        strip.text = element_text(size = 10))

# Predict non-zero part
# Social complexity
new_data <- data.frame(
  rugosity_station = mean(detour$rugosity_station),
  Station_richness = rep(min(detour$Station_richness):max(detour$Station_richness), each = 2),
  Site = rep(unique(detour$Site), times = 2)
)

draws <- hurdle_gammaM %>%
  epred_draws(newdata = new_data, 
              re_formula = NA, 
              dpar = c("mu", "hu"))
draws$hu <- 1-draws$hu

g1 <- ggplot(aes(x = Station_richness, y = Motivation_s), data = detour) +
  geom_point() +
  stat_lineribbon(aes(y = mu), data = draws, .width = c(.95, .80, .50), alpha = .5) +
  scale_fill_brewer(palette = "Blues") +
  scale_x_continuous(name = "Local species richness") +
  scale_y_continuous(name = "Predicted latency (s)") +
  facet_wrap(~ Site, 
             labeller = labeller(Site = 
                                   c("Carmabi" = "",
                                     "Water_Factory" = ""))) +
  plot_theme

g2 <- ggplot() +
  stat_lineribbon(aes(x = Station_richness, y = hu), data = draws, .width = c(.95, .80, .50), alpha = .5) +
  scale_fill_brewer(palette = "Blues") +
  scale_x_continuous(name = "Local species richness") +
  scale_y_continuous(name = NULL,
                     breaks = c(0, 0.25, 0.50, 0.75, 1.00),
                     limits = c(0, 1)) +
  plot_theme

# Structural complexity
new_data <- data.frame(
  Station_richness = 20,
  rugosity_station = seq(from = min(detour$rugosity_station), to = max(detour$rugosity_station), length.out = 100),
  Site = rep(unique(detour$Site), each = 100)
)

draws <- hurdle_gammaM %>%
  epred_draws(newdata = new_data, 
              re_formula = NA, 
              dpar = c("mu", "hu"))
draws$hu <- 1-draws$hu

g3 <- ggplot(aes(x = rugosity_station, y = Motivation_s), data = detour) +
  geom_point() +
  stat_lineribbon(aes(y = mu), data = draws, .width = c(.95, .80, .50), alpha = .5) +
  scale_fill_brewer(palette = "Blues") +
  scale_x_continuous(name = "Cleaning station rugosity") +
  scale_y_continuous(name = "Predicted latency (s)") +
  facet_wrap(~ Site, 
             labeller = labeller(Site = 
                                   c("Carmabi" = "Carmabi Reef",
                                     "Water_Factory" = "Water Factory Reef"))) +
  plot_theme

g4 <- ggplot() +
  stat_lineribbon(aes(x = rugosity_station, y = hu), data = draws, .width = c(.95, .80, .50), alpha = .5) +
  scale_fill_brewer(palette = "Blues") +
  scale_x_continuous(name = "Cleaning station rugosity") +
  scale_y_continuous(name = "Predicted probability of approach",
                     breaks = c(0, 0.25, 0.50, 0.75, 1.00),
                     limits = c(0, 1)) +
  plot_theme

plot_grid(g3, g1, ncol = 1, labels = c('a', 'b'), label_size = 12)

# Figure 3
plot_grid(g4, g2, ncol = 2, labels = c('a', 'b'), label_size = 12)