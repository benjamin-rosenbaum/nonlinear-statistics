rm(list=ls())
library("brms")
library("ggplot2")
library("emmeans")

data(ChickWeight)

df = ChickWeight
head(df)
str(ChickWeight)

ggplot(df, aes(x=Time, y=weight, col=Diet)) +
  geom_jitter(alpha=0.5) 

ggplot(df, aes(x=Time, y=weight, col=Diet)) +
  geom_jitter(alpha=0.5) +
  scale_y_log10()

# data actually consists of 50 timeseries, identified by "Chick"

df.sub = subset(df, Chick=="1")
ggplot(df.sub, aes(x=Time, y=weight, col=Diet)) +
  geom_point() +
  geom_line()

ggplot(df, aes(x=Time, y=weight, col=Diet, group=Chick)) +
  geom_line(, alpha=0.6) +
  scale_y_log10()

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# test model formula ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# We first test the nonlinear formula, without additional predictors (only Time).
# Gamma distribution for positive values is used. It already accounts for some 
# dispersion (variance scales with mean). We don't need a log-link, nonlinear 
# prediction model already is positive.

mod.test = bf(weight ~ wmax/(1.0+(wmax-w0)/w0*exp(-r*Time)),
              family = Gamma(link="identity"),
              w0 + wmax + r ~ 1,
              nl = TRUE)

# Priors are chosen, based on "reasonable" choice. Growth rate r is here is per 
# day, so 0.2=20% is already quite generous. Larger growth rates are unrealistic.

prior.test = c(prior(normal( 50, 20), nlpar="w0", lb=0),
               prior(normal(300,100), nlpar="wmax", lb=0),
               prior(normal(0.2,0.2), nlpar="r", lb=0))

# We could additionally perform prior predictive checks. In that case, the shape
# parameter of the Gamma distribution should also be changed:
# prior(exponential(1), class=shape, lb=0)

validate_prior(formula = mod.test,
               prior = prior.test,
               data = df)

fit.test = brm(mod.test,
               prior = prior.test,
               data = df,
               backend = "stanli",
               # sample_prior = "only", # for prior predictive checks
               cores = 4)

# Convergence looks good:
summary(fit.test)
plot(fit.test, ask=F)

# Model fit is also OK:
plot(conditional_effects(fit.test),
     points = TRUE)

# Now we check the distributional assumptions (Gamma residuals):
plot(conditional_effects(fit.test, method="posterior_predict"),
     points = TRUE)
pp_check(fit.test, ndraws=100)


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# RANDOM w0 ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# We know data are grouped by "Chick". Even if the previous fit looked OK, not 
# accounting for this pseudoreplication would lead to overly confident estimates
# (small standard deviations). We need a hierarchical model! In a linear model,
# we would use random intercepts / slopes. 
# Here, we have to decide which parameters vary with ~(1|Chick). Biologically,
# all would make sense. For simplicity, we here just go with w0~(1|Chick), which 
# is something like a random intercept. The full random effects model is more
# complex, and can be found at the end of this exercise.

## null model ------------------------------------------------------------------

# The task is to test if Diet affects growth rate and maximum size. We start with 
# a null model, that dies not include diet, but now accounts for pseudoreplication
# with a random effect.

mod.0 = bf(weight ~ wmax/(1.0+(wmax-w0)/w0*exp(-r*Time)),
           family = Gamma(link="identity"),
           w0   ~ (1|Chick),
           wmax ~ 1,
           r    ~ 1,
           nl = TRUE)

# Priors are the same, but the w0 prior is now for the joint w0 only. Priors for
# random effects (individual variation around joint mean) are defined automatically.

prior.0 = c(prior(normal( 50, 20), nlpar="w0", lb=0), 
            prior(normal(300,100), nlpar="wmax", lb=0),
            prior(normal(0.2,0.2), nlpar="r", lb=0))

validate_prior(formula = mod.0,
               prior = prior.0,
               data = df)

# brms is good at defining these random effects priors in LMMs, but here sd seems 
# much too wide (not a big deal, but we could make it more realistic).

prior.0 = c(prior(normal( 50, 20), nlpar="w0", lb=0), 
            prior(normal(300,100), nlpar="wmax", lb=0),
            prior(normal(0.2,0.2), nlpar="r", lb=0),
            prior(student_t(3, 0, 10), class ="sd", nlpar="w0", lb = 0))

validate_prior(formula = mod.0,
               prior = prior.0,
               data = df)

fit.0 = brm(mod.0,
            prior = prior.0,
            data = df,
            backend = "stanli",
            cores = 4)

# Convergence & model fit looks fine:
summary(fit.0)
# plot(fit.0, ask=F)

# Marginal predictions (without RE)
plot(conditional_effects(fit.0,
                         effects = "Time"),
     points = TRUE)

# Conditional predictions (with RE)
p = plot(conditional_effects(fit.0,
                             effects = "Time:Chick",
                             re_formula = NULL,
                             prob = 0),
         points = TRUE, plot = FALSE) 
p[[1]] + theme(legend.position = "none")

## r~Diet model ----------------------------------------------------------------

# Now we add Diet as a parameter and check if it has an effect on daily growth rate:

mod.1 = bf(weight ~ wmax/(1.0+(wmax-w0)/w0*exp(-r*Time)),
           family = Gamma(link="identity"),
           w0   ~ (1|Chick),
           wmax ~ 1,
           r    ~ 0+Diet, # avoids dummy-coding
           nl = TRUE)

prior.1 = c(prior(normal( 50, 20), nlpar="w0", lb=0), 
            prior(normal(300,100), nlpar="wmax", lb=0),
            prior(normal(0.2,0.2), nlpar="r", lb=0), # same prior for all Diet-levels
            prior(student_t(3, 0, 10), class="sd", nlpar="w0", lb = 0))

validate_prior(formula = mod.1,
               prior = prior.1,
               data = df)

fit.1 = brm(mod.1,
            prior = prior.1,
            data = df,
            backend = "stanli",
            cores = 4)

summary(fit.1)
# plot(fit.1, ask=F)

# Some difference in predictions is observed:
plot(conditional_effects(fit.1,
                         effects = "Time:Diet"),
     points = TRUE)

p = plot(conditional_effects(fit.1,
                         effects = "Time:Diet"),
     points = TRUE, plot = FALSE)
p[[1]] + facet_wrap(~Diet)

# Can plot parameters directly
plot(conditional_effects(fit.1,
                         nlpar = "r",
                         effects = "Diet"))

# Check pairwise contrasts
r.Diet = emmeans(fit.1, ~Diet, nlpar="r") 
r.Diet
pairs(r.Diet)

# Even if we can observe significant differences between Diet-specific growth rates,
# the whole model (r~Diet) should be tested against the null model (r~1), similar
# to ANOVA in a linear model

LOO(fit.1, fit.0)

# --> yes, strong evidence that this model performs better

## r,wmax~Diet model -----------------------------------------------------------

mod.2 = bf(weight ~ wmax/(1.0+(wmax-w0)/w0*exp(-r*Time)),
           family = Gamma(link="identity"),
           w0   ~ (1|Chick),
           wmax ~ 0+Diet,
           r    ~ 0+Diet,
           nl = TRUE)

prior.2 = c(prior(normal( 50, 20), nlpar="w0", lb=0), 
            prior(normal(300,100), nlpar="wmax", lb=0),
            prior(normal(0.2,0.2), nlpar="r", lb=0), 
            prior(student_t(3, 0, 10), class="sd", nlpar="w0", lb = 0))

validate_prior(formula = mod.2,
               prior = prior.2,
               data = df)

fit.2 = brm(mod.2,
            prior = prior.2,
            data = df,
            backend = "stanli",
            cores = 4)

summary(fit.2)
# plot(fit.2, ask=F)

plot(conditional_effects(fit.2,
                         effects = "Time:Diet"),
     points = TRUE)

p = plot(conditional_effects(fit.2,
                             effects = "Time:Diet"),
         points = TRUE, plot = FALSE)
p[[1]] + facet_wrap(~Diet)

plot(conditional_effects(fit.2,
                         nlpar = "r",
                         effects = "Diet"))

plot(conditional_effects(fit.2,
                         nlpar = "wmax",
                         effects = "Diet"))

LOO(fit.2, fit.1, fit.0)

# --> only very weak evidence that r,wmax~Diet performs better than r~Diet


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# RANDOM FULL ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Here it makes biologically sense to make all 3 parameters individuum-specific,
# to acount for pseudoreplication. We apply 2 statistical tricks to make this 
# work well:
# (1) To keep all parameters positive, we use unrestricted log-parameters, and 
#     then use exponential function transforming to linear (positive) scale
# (2) With more than 1 parameter varying between chick individuals, we use that 
#     they are potentially correlated. Just use some identifier "ID1" in all
#     random effects where correlation is modeled: (1|ID1|Chick)

## null model ------------------------------------------------------------------

mod.0 = bf(weight ~ wmax/(1.0+(wmax-w0)/w0*exp(-r*Time)),
           family = Gamma(link="identity"),
           nlf(w0  ~ exp(logw0)),
           nlf(wmax~ exp(logwmax)),
           nlf(r   ~ exp(logr)),
           logw0   ~ (1|ID1|Chick),
           logwmax ~ (1|ID1|Chick),
           logr    ~ (1|ID1|Chick),
           nl = TRUE)

# Again, we set our own priors for the random effect sds. Since parameters are on
# logscale, student_t(3,0,1) is sufficient. Default priors for correlation matrix 
# "L" are OK.

prior.0 = c(prior(normal( log(50),1), nlpar="logw0"),
            prior(normal(log(300),1), nlpar="logwmax"),
            prior(normal(log(0.2),1), nlpar="logr"),
            prior(student_t(3, 0, 1), class="sd", nlpar="logw0", lb = 0),
            prior(student_t(3, 0, 1), class="sd", nlpar="logwmax", lb = 0),
            prior(student_t(3, 0, 1), class="sd", nlpar="logr", lb = 0))

validate_prior(formula = mod.0,
               prior = prior.0,
               data = df)

fit.0 = brm(mod.0,
            prior = prior.0,
            data = df,
            backend = "stanli",
            cores = 4)

# Interesting, there seems to be a trade-off between growth rate and max weight
# cor(logwmax_Intercept,logr_Intercept) = -0.70
summary(fit.0)
# plot(fit.0, ask=F)

# Marginal predictions (without RE)
plot(conditional_effects(fit.0,
                         effects = "Time"),
     points = TRUE)

# Conditional predictions (with RE)
p = plot(conditional_effects(fit.0,
                             effects = "Time:Chick",
                             re_formula = NULL,
                             prob = 0),
         points = TRUE, plot = FALSE) 
p[[1]] + theme(legend.position = "none")

## r~Diet model ----------------------------------------------------------------

# These models work straightforward, just add "0+Diet" to the parameter in question.

mod.1 = bf(weight ~ wmax/(1.0+(wmax-w0)/w0*exp(-r*Time)),
           family = Gamma(link="identity"),
           nlf(w0  ~ exp(logw0)),
           nlf(wmax~ exp(logwmax)),
           nlf(r   ~ exp(logr)),
           logw0   ~ (1|ID1|Chick),
           logwmax ~ (1|ID1|Chick),
           logr    ~ 0+Diet+(1|ID1|Chick),
           nl = TRUE)

prior.1 = c(prior(normal( log(50),1), nlpar="logw0"),
            prior(normal(log(300),1), nlpar="logwmax"),
            prior(normal(log(0.2),1), nlpar="logr"),
            prior(student_t(3, 0, 1), class="sd", nlpar="logw0", lb = 0),
            prior(student_t(3, 0, 1), class="sd", nlpar="logwmax", lb = 0),
            prior(student_t(3, 0, 1), class="sd", nlpar="logr", lb = 0))

validate_prior(formula = mod.1,
               prior = prior.1,
               data = df)

fit.1 = brm(mod.1,
            prior = prior.1,
            data = df,
            backend = "stanli",
            cores = 4)

summary(fit.1)
# plot(fit.1, ask=F)

# Now, the difference between diets doesn't look that strong anymore:
plot(conditional_effects(fit.1,
                         effects = "Time:Diet"),
     points = TRUE)

p = plot(conditional_effects(fit.1,
                             effects = "Time:Diet"),
         points = TRUE, plot = FALSE)
p[[1]] + facet_wrap(~Diet)

# Parameter plots
plot(conditional_effects(fit.1,
                         nlpar = "logr",
                         effects = "Diet"))

# With the new random effects structure, model does not perform better than null model
LOO(fit.0, fit.1)

# --> Not sufficient evidence that difference in diets would explain more 
#     variation than individual variation

##  r,wmax~Diet model ----------------------------------------------------------

mod.2 = bf(weight ~ wmax/(1.0+(wmax-w0)/w0*exp(-r*Time)),
           family = Gamma(link="identity"),
           nlf(w0  ~ exp(logw0)),
           nlf(wmax~ exp(logwmax)),
           nlf(r   ~ exp(logr)),
           logw0   ~ (1|ID1|Chick),
           logwmax ~ 0+Diet+(1|ID1|Chick),
           logr    ~ 0+Diet+(1|ID1|Chick),
           nl = TRUE)

prior.2 = c(prior(normal( log(50),1), nlpar="logw0"),
            prior(normal(log(300),1), nlpar="logwmax"),
            prior(normal(log(0.2),1), nlpar="logr"),
            prior(student_t(3, 0, 1), class="sd", nlpar="logw0", lb = 0),
            prior(student_t(3, 0, 1), class="sd", nlpar="logwmax", lb = 0),
            prior(student_t(3, 0, 1), class="sd", nlpar="logr", lb = 0))

validate_prior(formula = mod.2,
               prior = prior.2,
               data = df)

fit.2 = brm(mod.2,
            prior = prior.2,
            data = df,
            backend = "stanli",
            cores = 4)

prior_summary(fit.2)

summary(fit.2)
# plot(fit.2, ask=F)

plot(conditional_effects(fit.2,
                         effects = "Time:Diet"),
     points = TRUE)

p = plot(conditional_effects(fit.2,
                             effects = "Time:Diet"),
         points = TRUE, plot = FALSE)
p[[1]] + facet_wrap(~Diet)

plot(conditional_effects(fit.2,
                         nlpar = "logr",
                         effects = "Diet"))

plot(conditional_effects(fit.2,
                         nlpar = "logwmax",
                         effects = "Diet"))

LOO(fit.0, fit.1, fit.2)

# --> Still not sufficient evidence that difference in diets would explain more 
# variation than individual variation
