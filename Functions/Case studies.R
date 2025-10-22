##############################################
###  Script for case studies   #########



# Load packages
library(sf)          # Spatial data handling
library(zoo)         # Time series operations
library(ffc)         # Forecasting framework for complex GAMs
library(mgcv)        # GAM modeling
library(dplyr)       # Data manipulation
library(mvgam)       # Multivariate GAMs for time series
library(spdep)       # Spatial dependence analysis
library(vital)       # Vital rates modeling
library(tidyr)       # Data tidying
library(ggbreak)    # Enables axis breaks in ggplot2 for better visualization of large value ranges
library(ggplot2)     # Data visualization
library(tsibble)     # Time series data structure
library(bbsBayes2)   # Access to BBS data and maps
ibrary(tidyverse)   # Unified collection of R packages for data science
library(distributional) # Distributional modeling



### (A) Case Study 1:  ##  Birds data set
# Fitting models with selected  bcr + Golden-winged warbler

# Load manually prepared bird count data with all BCRs
raw_data_prep <- read.table(file="raw_data_prep.txt", header = TRUE)

# Display the raw data
raw_data_prep

# Load BCR shapefile for spatial mapping
bcr_shp <- bbsBayes2::load_map("bcr")
class(bcr_shp)

# Assign raw data to working dataset
data_prep <- raw_data_prep

# Ensure strata names are treated as factors with correct levels
data_prep$strata_name <- factor(data_prep$strata_name,
                                levels = bcr_shp$strata_name)

# Select specific BCR strata for analysis
selected_strata <- c("BCR6", "BCR12", "BCR13", "BCR14", "BCR23", "BCR28", "BCR30")

# Define custom colors for each selected BCR
base_colors <- c(
  BCR6 = "darkgoldenrod3",
  BCR12 = "darkgreen",
  BCR13 = "chocolate1",
  BCR14 = "deepskyblue4",
  BCR23 = "darksalmon",
  BCR28 = "chartreuse3",
  BCR30 = "#F5C710"
)

# Figure 2(a)
# Plot selected BCRs using spatial data
ggplot(bcr_shp_select) +
  geom_sf(aes(fill = strata_name), color = "black") +
  scale_fill_manual(values = base_colors) +
  labs(title = "", fill = "Strata") +
  theme_minimal()


# Filter dataset to include only selected strata
data_prep_filter <- filter(data_prep, strata_name %in% selected_strata)

# Select relevant columns for modeling and visualization
data_prep_filter <- data_prep_filter %>%
  dplyr::select(strata_name, year, time, count, lat, lon)

# Set default theme for plots
theme_set(theme_bw())

# Figure 2(b)
# Plot observed bird counts by year for each strata
ggplot(data = data_prep_filter,
       aes(x = year, y = count, color = strata_name)) +
  geom_line(linewidth = 1) +
  facet_wrap(~strata_name, scales = "free_y") +
  scale_color_manual(values = base_colors) +
  labs(y = "Observed bird counts", color = "Strata") +
  theme_minimal()


# Split data into training and testing sets based on time
data_train1_1 <- data_prep_filter %>% filter(time <= 52)
data_test1_1 <- data_prep_filter %>% filter(time > 52)

# Fit GAM with tensor product smooth over latitude, longitude, and time
mod1_1 <- ffc_gam(
  count ~ te(lat, lon, time, bs = c('tp', 'tp', 'cr'), k = c(6, 6, 10)),
  time = 'time',
  data = data_train1_1,
  family = poisson(),
  select = TRUE,
  engine = 'bam',
  discrete = TRUE
)

# Check model class and summary
class(mod1_1)
summary(mod1_1)

# Convert training and testing data to tsibble format
data_train1_1 <- as_tsibble(data_train1_1, key = strata_name, index = year)
data_test1_1 <- as_tsibble(data_test1_1, key = strata_name, index = year)

# Generate forecasts from the fitted model
fc1_1 <- ffc::forecast(mod1_1, newdata = data_test1_1, type = "response", summary = FALSE)

# Evaluate forecast accuracy using energy score
scoringRules::es_sample(data_test1_1$count, do.call(rbind, lapply(fc1_1, unlist)))


# Prepare training and testing datasets
data_train1_2 <- data_prep_filter %>% filter(time <= 52)
data_test1_2 <- data_prep_filter %>% filter(time > 52)

# Convert strata names to numeric for modeling
data_train1_2$strata_num <- as.numeric(data_train1_2$strata_name)
data_test1_2$strata_num <- as.numeric(data_test1_2$strata_name)

# Fit GAM with strata-specific spline over year
mod1_2 <- ffc_gam(
  count ~ strata_name + s(year, by = strata_name, bs = 'bs', k = 15, id = 1),
  data = data_train1_2,
  time = "year",
  select = TRUE,
  family = nb()
)

# Summarize model
summary(mod1_2)

# Convert to tsibble format
data_train1_2 <- as_tsibble(data_train1_2, key = strata_name, index = year)
data_test1_2 <- as_tsibble(data_test1_2, key = strata_name, index = year)

# Forecast and evaluate
fc1_2 <- forecast(mod1_2, newdata = data_test1_2, summary = FALSE)
scoringRules::es_sample(data_test1_2$count, do.call(rbind, lapply(fc1_2, unlist)))

# Store forecast distribution
data_test1_2[["value"]] <- fc1_2

# Build fable object for downstream analysis
fc_ffc1_2 <- fabletools:::build_fable(data_test1_2, response = "count", distribution = "value")



# Prepare training and testing datasets
data_train1_3 <- data_prep_filter %>% filter(time <= 52)
data_test1_3 <- data_prep_filter %>% filter(time > 52)

# Convert strata names to numeric
data_train1_3$strata_num <- as.numeric(data_train1_3$strata_name)
data_test1_3$strata_num <- as.numeric(data_test1_3$strata_name)

# Fit functional time series model with random effects
mod1_3 <- ffc_gam(
  count ~ strata_name + fts(strata_name, bs = 're', time_k = 15, time_bs = "bs"),
  data = data_train1_3,
  time = "year",
  select = TRUE,
  family = nb()
)


# Summarize model
summary(mod1_3)

# Convert to tsibble format
data_train1_3 <- as_tsibble(data_train1_3, key = strata_name, index = year)
data_test1_3 <- as_tsibble(data_test1_3, key = strata_name, index = year)

# Forecast using autoregressive dynamic functional model
fc1_3 <- forecast(mod1_3, newdata = data_test1_3, model = "ARDF", K = 3, lag = 3, summary = FALSE)

# Evaluate forecast accuracy
scoringRules::es_sample(data_test1_3$count, do.call(rbind, lapply(fc1_3, unlist)))

# Store forecast distribution
data_test1_3[["value"]] <- fc1_3

# Build fable object
fc_ffc1_3 <- fabletools:::build_fable(data_test1_3, response = "count", distribution = "value")



#######################################################################################################################

### (B) Case Study 2:  Queensland mortality data


data_p <- qld_mortality

# Calculate log mortality rate per 1000 individuals
data_p$mortality_rate <- log((data_p$deaths / data_p$population) * 1000)

# Plot mortality rate by age and year, separated by sex
ggplot(data_p, aes(x = age, y = mortality_rate, color = factor(year))) +
  geom_line() +
  facet_wrap(~ sex) +
  theme_minimal() +
  labs(title = "",
       y = "log(mortality rate per 1000 individuals)")

# Filter Australian mortality data for Queensland, excluding 'total' sex category
# and limiting to years >= 1980 and ages <= 100
qld_mortality1 <- aus_mortality |>
  dplyr::filter(
    State == "Queensland", Sex != "total",
    Year >= 1980,
    Age <= 100
  )

# Split into training (before 2019) and testing (2019 only) sets
data_train2_1 <- qld_mortality1 %>% dplyr::filter(qld_mortality$year < 2019)
data_test2_1 <- qld_mortality1 %>% dplyr::filter(qld_mortality$year == 2019)


# Fit Lee-Carter model to log mortality rates
mod2_1 <- data_train2_1 |> model(lee_carter = LC(log(Mortality)))

# Generate 1000 simulations for 1-step ahead forecast
mod2_1 |> generate(h = 1, times = 1000) |> dplyr::arrange(Sex, Age)

# Forecast mortality rates and join with test data
fc_samples2_1 <- mod2_1 |>
  forecast(h = 1) |>
  tibble::as_tibble() |>
  dplyr::left_join(data_test2_1 |> dplyr::select(-Mortality)) |>

  # Simulate death counts by multiplying mortality rate samples with exposure
  dplyr::mutate(
    .sim = generate(Mortality, 1000),
    .sim = purrr::map2(.sim, Exposure, ~ .x * .y)
  )

# Evaluate forecast accuracy using energy score
scoringRules::es_sample(
  fc_samples2_1$Deaths,
  do.call(rbind, lapply(fc_samples2_1$.sim, unlist))
)


# Re-filter data (same as above for consistency)
qld_mortality1 <- aus_mortality |>
  dplyr::filter(
    State == "Queensland", Sex != "total",
    Year >= 1980,
    Age <= 100
  )


# Split into training and testing sets
data_train2_2 <- qld_mortality1 %>% dplyr::filter(qld_mortality$year < 2019)
data_test2_2 <- qld_mortality1 %>% dplyr::filter(qld_mortality$year == 2019)

# Fit Functional Data Model to log mortality rates
mod2_2 <- data_train2_2 |> model(fdm = FDM(log(Mortality)))

# Forecast and simulate death counts
fc_samples2_2 <- mod2_2 |>
  forecast(h = 1) |>
  tibble::as_tibble() |>
  dplyr::left_join(data_test2_2 |> dplyr::select(-Mortality)) |>
  dplyr::mutate(
    .sim = generate(Mortality, 1000),
    .sim = purrr::map2(.sim, Exposure, ~ .x * .y)
  )

# Score forecasts using energy score
scoringRules::es_sample(
  fc_samples2_2$Deaths,
  do.call(rbind, lapply(fc_samples2_2$.sim, unlist))
)


# Prepare training data with indicator for age zero (infant mortality)
data_train2_3 <- qld_mortality %>%
  dplyr::mutate(is_zero = ifelse(age == 0, 1, 0)) %>%
  dplyr::filter(year < 2018) %>%
  tsibble::as_tsibble(key = c(age, sex), index = year)

# Prepare test data for years 2018–2019
data_test2_3 <- qld_mortality %>%
  dplyr::mutate(is_zero = ifelse(age == 0, 1, 0)) %>%
  dplyr::filter(year >= 2018 & year <= 2019) %>%
  tsibble::as_tsibble(key = c(age, sex), index = year)

# Fit dynamic GAM with functional time series components
mod2_3 <- ffc_gam(
  deaths ~
    offset(log(population)) +         # Adjust for population size
    sex * is_zero +                   # Interaction for infant mortality by sex
    fts(year, mean_only = TRUE, bs = "tp", time_k = 35) +  # Shared time-varying mean
    fts(age, by = sex, bs = "cr", k = 25, time_k = 25),    # Age-specific deviations by sex
  time = "year",
  data = data_train2_3,
  family = poisson(),
  engine = "bam",
  discrete = TRUE,
  select = TRUE
)

# Summarize model
summary(mod2_3)

# Convert training and testing data to tsibble format
data_train2_3 <- as_tsibble(data_train2_3, key = c(age, sex), index = year)
data_test2_3 <- as_tsibble(data_test2_3, key = c(age, sex), index = year)

# Forecast using Gaussian Process Dynamic Factor model
fc2_3 <- forecast(
  object = mod2_3,
  newdata = data_test2_3,
  model = 'GPDF',
  K = 8,
  summary = FALSE
)

# Store forecast distribution
data_test2_3[["value"]] <- fc2_3

# Build fable object for analysis
fc_ffc2_3 <- fabletools:::build_fable(
  data_test2_3,
  response = "deaths",
  distribution = "value"
)

# Score forecasts using energy score
scoringRules::es_sample(
  data_test2_3$deaths,
  do.call(rbind, lapply(fc2_3, unlist))
)

#######################################################################################################################

### (C ) Case study 3:  Lyme borreliosis weekly seasonality forecasting


theme_set(theme_gray())

# Prepare data for plotting
data_p <- lyme |>
  rename(casesNorth = cases, popNorth = pop) |>
  select(-date, -fyear)

# Reshape to long format for plotting
data_p_long <- data_p |>
  pivot_longer(cols = starts_with("cases"), names_to = "region", values_to = "cases") |>
  mutate(date = as.Date(paste(year, week, 1, sep = "-"), "%Y-%U-%u")) |>
  arrange(region, date) |>
  group_by(region) |>
  mutate(smooth_cases = zoo::rollmean(cases, k = 5, fill = NA, align = "right")) |>
  ungroup()

# Rename regions for clarity
data_p_long$region <- factor(data_p_long$region,
                             levels = c("casesEast", "casesNorth", "casesSouth", "casesWest"),
                             labels = c("East", "North", "South", "West"))

# Assign custom colors to regions
region_colors <- c(R1 = "orchid4", R2 = "#A9A9A9", R3 = "steelblue1", R4 = "tan2")
data_p_long$region_color <- region_colors[data_p_long$region]

# Plot smoothed cases over time
ggplot(data_p_long, aes(x = date, y = smooth_cases, color = region_color)) +
  geom_line(size = 0.6) +
  facet_wrap(~ region, ncol = 2, scales = "free_y") +
  scale_color_identity() +
  labs(title = "", x = "Time (weeks)", y = "Smoothed cases (rolling mean of 5 weeks)") +
  theme_minimal() +
  theme(strip.text = element_text(face = "bold"),
        panel.grid.minor = element_blank(),
        legend.position = "none")


# Model 3_1

# Combine regional data into a single long-format tibble
lyme_region <- bind_rows(
  tibble(year = lyme$year, week = lyme$week, time = 1:NROW(lyme),
         pop = lyme$popEast, cases = lyme$casesEast, region = 'east'),
  tibble(year = lyme$year, week = lyme$week, time = 1:NROW(lyme),
         pop = lyme$popSouth, cases = lyme$casesSouth, region = 'south'),
  tibble(year = lyme$year, week = lyme$week, time = 1:NROW(lyme),
         pop = lyme$popWest, cases = lyme$casesWest, region = 'west')
) |>
  mutate(region = factor(region)) |>
  mutate(yearweek = tsibble::make_yearweek(year = year, week = week)) |>
  group_by(region) |>
  mutate(time_ord = as.numeric(ordered(yearweek))) |>
  tsibble::as_tsibble(index = time_ord, key = region)

# Plot cases over time by region
lyme_region |> autoplot(.vars = cases)

# Split into training and testing sets
tsibble_train <- lyme_region |> filter(year <= 2017)
tsibble_test <- lyme_region |> filter(year > 2017)

data_train3_1 <- tsibble_train |> tibble::as_tibble()
data_test3_1 <- tsibble_test |> tibble::as_tibble()

# Forecast horizon
h <- as.numeric(max(tsibble_test$yearweek) - min(tsibble_test$yearweek) + 1)

# Fit ARIMA model with Box-Cox transformation and population as covariate
mod3_1 <- tsibble_train |>
  model(arima = AR(
    fabletools::box_cox(cases, feasts::guerrero(cases)) ~
      order(52) + xreg(log(pop))
  ))

# Forecast and plot
fc3_1 <- mod3_1 |> forecast(new_data = tsibble_test)

fc3_1 |> autoplot(tsibble_train) +
  geom_line(data = tsibble_test, aes(y = cases)) +
  ggtitle('AR(52) with Box-Cox forecast')

# Accuracy metrics
fc3_1 |> fabletools::accuracy(tsibble_test,
                              measures = list(interval_accuracy_measures, distribution_accuracy_measures))

# Energy score for each region
east_rows <- which(data_test3_1$region == 'east')
scoringRules::es_sample(data_test3_1$cases[east_rows],
                        do.call(rbind, lapply(fc3_1$cases, function(x) unlist(distributional::generate(x, times = 500))))[east_rows, ])

west_rows <- which(data_test3_1$region == 'west')
scoringRules::es_sample(data_test3_1$cases[west_rows],
                        do.call(rbind, lapply(fc3_1$cases, function(x) unlist(distributional::generate(x, times = 500))))[west_rows, ])

south_rows <- which(data_test3_1$region == 'south')
scoringRules::es_sample(data_test3_1$cases[south_rows],
                        do.call(rbind, lapply(fc3_1$cases, function(x) unlist(distributional::generate(x, times = 500))))[south_rows, ])


# Model 3_2

# Prepare data for FTS model
data_train3_2 <- tsibble_train |> tibble::as_tibble()
data_test3_2 <- tsibble_test |> tibble::as_tibble()

# Fit FTS model with seasonal and regional effects
mod3_2 <- ffc_gam(
  cases ~ offset(log(pop)) +
    region +
    fts(year, mean_only = TRUE, time_k = 22) +
    fts(week, bs = 'cc', k = 20, time_k = 22, share_penalty = FALSE) +
    fts(week, bs = 'cc', k = 15, time_k = 22, by = region),
  knots = list(week = c(0.5, 52.5)),
  time = 'year',
  data = data_train3_2,
  family = poisson(),
  engine = 'bam',
  discrete = TRUE,
  select = TRUE,
  nthreads = 3
)

summary(mod3_2)

# Forecast using ETS for basis coefficients
fc3_2 <- forecast(
  object = mod3_2,
  newdata = data_test3_2,
  model = 'ETS',
  summary = FALSE
)

# Convert forecasts to fable format
newdata <- tsibble_test
newdata[['value']] <- fc3_2

fc_ffc3_2 <- fabletools:::build_fable(
  newdata |> ungroup() |> tsibble::as_tsibble(index = time_ord, key = region),
  response = 'cases',
  distribution = 'value'
)

# Accuracy metrics
fc_ffc3_2 |> fabletools::accuracy(tsibble_test,
                                  measures = list(interval_accuracy_measures, distribution_accuracy_measures))

# Energy score for each region
east_rows <- which(data_test3_2$region == 'east')
scoringRules::es_sample(data_test3_2$cases[east_rows],
                        do.call(rbind, lapply(fc3_2, unlist))[east_rows, ])

west_rows <- which(data_test3_2$region == 'west')
scoringRules::es_sample(data_test3_2$cases[west_rows],
                        do.call(rbind, lapply(fc3_2, unlist))[west_rows, ])

south_rows <- which(data_test3_2$region == 'south')
scoringRules::es_sample(data_test3_2$cases[south_rows],
                        do.call(rbind, lapply(fc3_2, unlist))[south_rows, ])


# Figure 6
# Load ggbreak for axis breaks in plots
library(ggbreak)

# Create data frame with energy scores for three models
df1 <- data.frame(
  Model = c("Tensor", "Smooth", "ffc"),
  Accuracy = c(20775071, 101.73, 98.15)  # Note: Tensor model has a very large score
)

# Plot with broken y-axis to handle large value disparity
ggplot(df1, aes(x = Model, y = Accuracy, fill = Model)) +
  geom_col(width = 0.4) +
  scale_y_break(c(150, 2e7), scales = 0.3) +  # Break between 150 and 20M
  coord_flip() +
  scale_fill_brewer(palette = "Set2") +
  geom_text(aes(label = ifelse(Accuracy > 1000, "20.8M", round(Accuracy, 2))),
            hjust = -0.1) +
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "", y = "Energy score", x = "Model")


# Figure 7
# Create data frame with energy scores for mortality models
df2 <- data.frame(
  Model = c("Lee-Carter", "FDM", "ffc"),
  Accuracy = c(573.44, 225.63, 193.52)
)

# Plot energy scores with horizontal bars
ggplot(df2, aes(x = reorder(Model, Accuracy), y = Accuracy, fill = Model)) +
  geom_col(stat = 'identity', width = 0.4) +
  coord_flip() +
  scale_fill_brewer(palette = "Set2") +
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "", y = "Energy score", x = "Model")


# Figure 8
# Create data frame with energy scores by region and model
df3 <- data.frame(
  Model = rep(c("BoxCox_AR", "ffc"), each = 3),
  Region = rep(c("East", "West", "South"), times = 2),
  Energy = c(12.51, 13.89, 11.95,   # BoxCox_AR
             9.31, 13.25, 11.62)    # ffc
)

# Plot grouped bar chart comparing models across regions
ggplot(df3, aes(x = Region, y = Energy, fill = Model)) +
  geom_bar(stat = "identity", position = position_dodge()) +
  coord_flip() +
  labs(y = "Energy score", x = "Region") +
  scale_fill_manual(values = c("BoxCox_AR" = "#66c2a5", "ffc" = "#fc8d62")) +
  theme_minimal()

