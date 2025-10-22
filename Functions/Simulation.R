#######################  With  Poisson  Data        ###################################

library(ffc)
library(mgcv)
library(mvgam)
library(dplyr)
library(tidyr)
library(ggplot2)
library(collapse)
library(patchwork)

# Function to generate a random covariance matrix where all variables
# have unit variance (i.e. diagonals are all 1)
random_Sigma <- function(N) {
  L_Omega <- matrix(0, N, N)
  L_Omega[1, 1] <- 1
  for (i in 2:N) {
    bound <- 1
    for (j in 1:(i - 1)) {
      L_Omega[i, j] <- runif(1, -sqrt(bound), sqrt(bound))
      bound <- bound - L_Omega[i, j]^2
    }
    L_Omega[i, i] <- sqrt(bound)
  }
  Sigma <- L_Omega %*% t(L_Omega)

  return(Sigma)
}

# Function to simulate background spatial points uniformly over a space
simulate_spatial <- function() {
  N_points <- 500 # define no of points
  lon <- runif(N_points, min = 150, max = 155) # generate longitudinal values
  lat <- runif(N_points, min = -20, max = -19) # generate latitudinal values

  # Set up spatial basis functions as a tensor product of lat and lon;
  # keep this number small so there are noticeable spatiotemporal 'clusters'
  sm <- smoothCon(te(lon, lat, k = 6),
                  data = data.frame(lon, lat),
                  knots = NULL
  )[[1]]

  # The design matrix for this smooth is in the 'X' slot
  des_mat <- sm$X

  # Simulate a variance-covariance matrix for the correlated time series model
  Sigma <- random_Sigma(N = NCOL(des_mat))

  # Now simulate the temporal evolution of the basis coefficients as a correlated
  # AR1 process
  N_timepoints <- 12
  basis_coefs <- matrix(NA, nrow = N_timepoints, ncol = NCOL(Sigma))
  ars <- runif(NCOL(Sigma), 0.5, 0.75)
  basis_coefs[1, ] <- mgcv::rmvn(1, mu = rep(0, NCOL(Sigma)), V = Sigma)
  for (t in 2:N_timepoints) {
    basis_coefs[t, ] <- mgcv::rmvn(1,
                                   mu = basis_coefs[t - 1, ] * ars,
                                   V = Sigma
    )
  }

  # Simulate the latent spatiotemporal process using the design matrix
  # from the tensor product smoother
  st_process <- do.call(
    rbind,
    lapply(seq_len(N_timepoints), function(t) {
      data.frame(
        lat = lat,
        lon = lon,
        time = t,
        # Keep the latent process real-valued (don't use abs())
        process = des_mat %*% basis_coefs[t, ]
      )
    })
  )



  # Now take noisy observations at some of the points (100)
  obs_points <- sample(1:N_points, size = 100, replace = FALSE)
  obs_points <- data.frame(
    lat = lat[obs_points],
    lon = lon[obs_points]
  ) %>%
    dplyr::mutate(series = 1:NROW(.))

  # Keep only the process data at these points
  st_process %>%
    dplyr::inner_join(obs_points, by = c("lat", "lon")) %>%
    # now take noisy Poisson observations of the process,
    # with an additional intercept so that the counts aren't ridiculously small
    dplyr::mutate(obs = rpois(NROW(.), exp(1.5 + process))) -> data

  data$series <- factor(data$series, levels = sort(unique(data$series)))

  # Arrange the data
  data %>%
    dplyr::arrange(time, series) -> data

  # Split into training and testing
  data_train <- data %>%
    dplyr::filter(time <= 11)
  data_test <- data %>%
    dplyr::filter(time == 12)

  return(list(
    data_train = data_train,
    data_test = data_test,
    st_process=st_process,
    pois_data=data
  ))
}

# Function to fit tensor product and ffc models to simulated data
fit_spatial_mods <- function(data_train, data_test, iter = 1) {
  # Fit both models to data_train, making sure to
  # use Poisson observation models; use k = 5 for spatial
  # terms as this is more than enough and will make sims a bit faster
  mod_Tensor <- ffc_gam(
    obs ~ te(lat, lon, time,
             bs = c("tp", "tp", "cr"),
             k = c(5, 5, 10)
    ),
    time = "time",
    data = data_train,
    family = poisson(),
    discrete = TRUE,
    engine = "bam"
  )

  mod_Dynamic_Tensor <- ffc_gam(
    obs ~
      # Always best to forecast the mean level separately
      fts(lat,
          mean_only = TRUE,
          time_k = 10
      ) +
      fts(lat, lon,
          bs = "tp", k = 5,
          time_k = 10
      ),
    select = TRUE,
    time = "time",
    data = data_train,
    family = poisson(),
    discrete = TRUE,
    engine = "bam"
  )

  # Compute forecasts and return Energy scores
  fc1 <- forecast(
    mod_Tensor,
    newdata = data_test,
    summary = FALSE
  )

  fc2 <- forecast(
    mod_Dynamic_Tensor,
    newdata = data_test,
    model = "GPDF",
    K = 3,
    summary = FALSE
  )

  score1 <- scoringRules::es_sample(
    data_test$obs,
    do.call(
      rbind,
      lapply(fc1, unlist)
    )
  )

  score2 <- scoringRules::es_sample(
    data_test$obs,
    do.call(
      rbind,
      lapply(fc2, unlist)
    )
  )
  data.frame(
    model = c("tensor", "ffc"),
    energy = c(score1, score2),
    iter = iter
  )
}

# Test the functions out by running a single iteration
simdat <- simulate_spatial()


## Figure 1(a)
# Visualise the process
ggplot(simdat$st_process, aes(x = lon, y = lat, colour = process)) +
  geom_point(size = 3) +
  facet_wrap(~time) +
  scale_colour_gradientn(colours = viridis::viridis(10),
                         breaks = waiver(), n.breaks = 6) +
  theme_classic() +
  labs(x = "Longitude", y = "Latitude")


## Figure 1(b)
# Visualise the observations over time
ggplot(simdat$pois_data, aes(x = lon, y = lat, colour = obs)) +
  geom_point(size = 3) +
  facet_wrap(~time) +
  scale_colour_gradientn(colours = viridis::viridis(10),
                         breaks = waiver(), n.breaks = 6) +
  theme_classic() +
  labs(x = "Longitude", y = "Latitude")


##
modresults <- fit_spatial_mods(
  data_train = simdat$data_train,
  data_test = simdat$data_test
)


# Now run 10 iterations to compare the models more effectively
n_sims <- 50

sim_results <-
  do.call(
    rbind,
    lapply(1:n_sims, function(x) {
      cat("Processing simulation", x, "of", n_sims, "...\n")
      simdat <- simulate_spatial()
      fit_spatial_mods(
        simdat$data_train,
        simdat$data_test,
        iter = x
      )
    })
  )


#  Figure 5
####### (A) Plots for differences in ES

sim_results1 <- sim_results %>%
  pivot_wider(names_from = model, values_from = energy) %>%
  mutate(diff_energy=tensor-ffc)


ggplot(sim_results1, aes(y = diff_energy)) +
  geom_boxplot(color = "brown", fill = "aquamarine3") + # Add border color and fill color
  labs(title = "", y = "Energy scores differences (values > 0 favour ffc predictions)") +
  geom_hline(yintercept=0, linetype="dashed",
             color = "blue", size=2) +
  theme_classic() +
  theme(axis.text.x = element_blank())

