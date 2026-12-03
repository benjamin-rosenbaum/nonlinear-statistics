rm(list=ls())
library("ggplot2")
library("brms")
library("rTPC")

df = chlorella_tpc
str(df)

df.sub = df
df.sub = subset(df.sub, process=="adaptation")
df.sub = subset(df.sub, flux=="photosynthesis")

ggplot(df.sub, aes(x=temp, y=rate) ) +
  geom_jitter(alpha=0.5)

ggplot(df.sub, aes(x=temp, y=rate, col=growth_temp, group=curve_id) ) +
  geom_line(alpha=0.5)

df = df.sub

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# null model ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Convert temperature to Kelvin and supply constants as columns in the dataframe.
df$tk = df$temp+273.15
df$k = 0.00008617
df$tref = 20 + 273.15

ggplot(df, aes(x=tk, y=rate)) +
  geom_jitter(alpha=0.5)

model.1 = bf(rate ~ b0*exp(-Ea/k*(1/tk-1/tref))/(1+exp(Eh/k*(1/Th-1/tk))),
             b0 + Ea + Eh + Th ~ 1,
             nl = TRUE)

default_prior(model.1,
              family = Gamma(link="identity"),
              data = df
)

# Priors based on "reasonable" values from the literature (Ea and Eh).
# b0 is avg rate at tref = 293.15 K
# Th is location parameter, specifying local optimum (but is not identical to opt)
# Also, better prior for the shape parameter of the Gamma distribution
prior.1 = c(prior(normal(1,1), nlpar="b0", lb=0),
            prior(normal(0.6,0.2), nlpar="Ea", lb=0),
            prior(normal(3.0,0.5), nlpar="Eh", lb=0),
            prior(normal(315,5), nlpar="Th", lb=0),
            prior(exponential(1), class=shape, lb=0)
)


# Supply starting values, otherwise MCMC might fail
init = list(b_b0 = 1, b_Ea = 0.5, b_Eh = 1, b_Th = 315)
init.1 = rep(list(init), 4) # for 4 chains

# prior predictive check
fit.1.prior = brm(model.1,
                  prior = prior.1,
                  family = Gamma(link="identity"),
                  init = init.1,
                  data = df,
                  sample_prior = "only", # prior predictive check
                  backend = "stanli",
                  cores = 4)

# Prior predictions roughly approximate data, so we go along with the priors.
plot(conditional_effects(fit.1.prior, 
                         effect="tk"),
     points = TRUE)

# actual fit
fit.1 = brm(model.1,
            prior = prior.1,
            family = Gamma(link="identity"),
            init = init.1,
            data = df,
            backend = "stanli",
            cores = 4)

summary(fit.1)
# plot(fit.1, ask=F)

# Checking if parameter estimates are strongly correlated. Depending on nonlinear
# model structure and data quality, this could hinder model identification.
# But here it's fine, some correlation is not an issue in Bayesian statistics.
library("bayesplot")
draws =  as_draws_array(fit.1)
mcmc_pairs(
  draws,
  regex_pars = "^b_",
  off_diag_fun="hex"
)

# Model fits data well
plot(conditional_effects(fit.1, 
                         effect="tk"),
     points = TRUE)

# Checking distributional assumptions 
plot(conditional_effects(fit.1, 
                         effect="tk",
                         method="posterior_predict"),
     points = TRUE)
pp_check(fit.1, ndraws=200)

# DHARMa package is a better tool for that. 
# simres = DHARMa.helpers::dh_check_brms(fit.1, integer = TRUE)
# For unknown reasons, DHARMa.helpers package does not work for me-
# But DHARMa checks can be generated manually:
model.check = DHARMa::createDHARMa(
  simulatedResponse = t(posterior_predict(fit.1)),
  observedResponse = df$rate,
  fittedPredictedResponse = apply(t(posterior_epred(fit.1)), 1, mean),
  integerResponse = FALSE)
plot(model.check)

# It's not perfect. We could use a different residual distribution, or model the 
# Gamma shape parameter in dependence of a predictor. We'll leave it for now and 
# hope that it's getting better in the next models.

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# b0 ~ growth_temp ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Testing if growth_temperature (adaptation) changes rates. Make parameter b0
# depend on scale(growth_temp). Scaling numerical predictors simplifies prior 
# definition. Intercept = b0(mean), Slope = change within 1sd.
# Attention: b0 needs to stay positive, can't enforce that on b0~scale(growth_temp).
# So if you get trouble with convergence, use log-link, or just replace b0 by exp(b0)
# in formula and use unrestricted b0 model

model.2 = bf(rate ~ b0*exp(-Ea/k*(1/tk-1/tref))/(1+exp(Eh/k*(1/Th-1/tk))),
             Ea + Eh + Th ~ 1,
             b0 ~ scale(growth_temp),
             nl = TRUE)

default_prior(model.2,
              family = Gamma(link="identity"),
              data = df
)

prior.2 = c(prior(normal(1,1), nlpar="b0", coef="Intercept"), 
            prior(normal(0,1), nlpar="b0", coef="scalegrowth_temp"), 
            prior(normal(0.6,0.2), nlpar="Ea", lb=0),
            prior(normal(3.0,0.5), nlpar="Eh", lb=0),
            prior(normal(315,5), nlpar="Th", lb=0),
            prior(exponential(1), class=shape, lb=0)
)

init = list(b_b0 = c(1,0), 
            b_Ea = 0.5, 
            b_Eh = 1, 
            b_Th = 315)
init.2 = rep(list(init), 4)

fit.2 = brm(model.2,
            prior = prior.2,
            family = Gamma(link="identity"),
            init = init.2,
            data = df,
            backend = "stanli",
            cores = 4)

summary(fit.2)
# plot(fit.2, ask=F)

# There is an observable effect of growth_temp on rate via b0.
plot(conditional_effects(fit.2, 
                         effect="tk:growth_temp"),
     points = TRUE)

# Plotting b0~growth_temp model
plot(conditional_effects(fit.2,
                         nlpar="b0",
                         effect="growth_temp")
)

# Check P(slope<0) posterior probability
hypothesis(fit.2, "b0_scalegrowth_temp<0")

# We already checked "siginificance" of slope. Additionally, perform model comp.
# with null model. (Necessary, if more than just 1 slope to check)
LOO(fit.1, fit.2)

# --> performs better!

# # For completeness, posterior predictive checks
# pp_check(fit.2, ndraws=200)
# # simres <- DHARMa.helpers::dh_check_brms(fit.2, integer = TRUE)
# model.check <- DHARMa::createDHARMa(
#   simulatedResponse = t(posterior_predict(fit.2)),
#   observedResponse = df$rate,
#   fittedPredictedResponse = apply(t(posterior_epred(fit.2)), 1, mean),
#   integerResponse = FALSE)
# plot(model.check)


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# all ~ growth_temp ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# b0 just determines scaling of the whole rate-curve, it does not change optimal
# temperature. Make all parameters depend on growth_temp to check if optimum changes.

model.3 = bf(rate ~ b0*exp(-Ea/k*(1/tk-1/tref))/(1+exp(Eh/k*(1/Th-1/tk))),
             b0 + Ea + Eh + Th ~ scale(growth_temp),
             nl = TRUE)

default_prior(model.3,
              family = Gamma(link="identity"),
              data = df
)

prior.3 = c(prior(normal(1,1), nlpar="b0", coef="Intercept"), 
            prior(normal(0,1), nlpar="b0", coef="scalegrowth_temp"), 
            prior(normal(0.6,0.2), nlpar="Ea", coef="Intercept"),
            prior(normal(0,0.2), nlpar="Ea", coef="scalegrowth_temp"),
            prior(normal(3.0,0.5), nlpar="Eh", coef="Intercept"),
            prior(normal(0,0.5), nlpar="Eh", coef="scalegrowth_temp"),
            prior(normal(315,5), nlpar="Th", coef="Intercept"),
            prior(normal(0,10), nlpar="Th", coef="scalegrowth_temp"),            
            prior(exponential(1), class=shape, lb=0)
)

init = list(b_b0 = c(1,0), 
            b_Ea = c(0.5,0), 
            b_Eh = c(1,0), 
            b_Th = c(315,0))
init.3 = rep(list(init), 4)

fit.3 = brm(model.3,
            prior = prior.3,
            family = Gamma(link="identity"),
            init = init.3,
            data = df,
            backend = "stanli",
            cores = 4)

summary(fit.3)
# plot(fit.3, ask=F)

# Optimum shifts a bit, but is this really significant?
plot(conditional_effects(fit.3, 
                         effect="tk:growth_temp"),
     points = TRUE)

# There is some effect on other parameters, too (Eh)
plot(conditional_effects(fit.3,
                         nlpar="b0",
                         effect="growth_temp")
)
plot(conditional_effects(fit.3,
                         nlpar="Ea",
                         effect="growth_temp")
)
plot(conditional_effects(fit.3,
                         nlpar="Eh",
                         effect="growth_temp")
)
plot(conditional_effects(fit.3,
                         nlpar="Th",
                         effect="growth_temp")
)

# Model comparison with previous model
LOO(fit.2, fit.3)

# --> Data does not sufficiently support model with shifting temp. opt.

# # For completeness, posterior predictive checks
# pp_check(fit.3, ndraws=200)
# # simres <- DHARMa.helpers::dh_check_brms(fit.3, integer = TRUE)
# model.check <- DHARMa::createDHARMa(
#   simulatedResponse = t(posterior_predict(fit.3)),
#   observedResponse = df$rate,
#   fittedPredictedResponse = apply(t(posterior_epred(fit.3)), 1, mean),
#   integerResponse = FALSE)
# plot(model.check)

