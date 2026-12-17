library(tidyverse)
library(psych)
library(sandwich)
library(lmtest)
library(marginaleffects)
library(flextable)
library(modelsummary)
library(car)

adoption_raw <- read.csv("adoption_merged.csv")

# Data preparation and choosing appropriate models
# Version 1: adoption of a STRONG quota
adopt_strong <- adoption_raw |>
  filter(!is.na(effquota)) |>                         # drop years without quota data
  arrange(country_name, year) |>
  group_by(country_name) |>
  mutate(strong          = effquota == 2,             # status: has a strong quota
         strong_at_start = first(strong),             # strong quota already in first year?
         adopt           = as.integer(strong & !lag(strong, default = first(strong))),
         first_adopt     = suppressWarnings(min(year[adopt == 1]))) |>
  filter(!strong_at_start,                            # drop countries that start with one
         year <= first_adopt) |>                      # keep years up to the first adoption
  ungroup() |>
  mutate(period = cut(year, breaks = c(1999, 2007, 2015, 2023),
                      labels = c("2000–2007", "2008–2015", "2016–2023")))

# Version 2: adoption of ANY quota (weak or strong)
adopt_any <- adoption_raw |>
  filter(!is.na(effquota)) |>
  arrange(country_name, year) |>
  group_by(country_name) |>
  mutate(quota           = effquota > 0,              # status: has any quota
         quota_at_start  = first(quota),
         adopt           = as.integer(quota & !lag(quota, default = first(quota))),
         first_adopt     = suppressWarnings(min(year[adopt == 1]))) |>
  filter(!quota_at_start,
         year <= first_adopt) |>
  ungroup() |>
  mutate(period = cut(year, breaks = c(1999, 2007, 2015, 2023),
                      labels = c("2000–2007", "2008–2015", "2016–2023")))

# Checks for 2 versions of models
# Version 1
sum(adopt_strong$adopt)                    # number of adoptions (should be 33)
n_distinct(adopt_strong$country_name)      # countries (should be 70)
table(adopt_strong$period, adopt_strong$adopt)

# Version 2
sum(adopt_any$adopt)
n_distinct(adopt_any$country_name)
table(adopt_any$period, adopt_any$adopt)

# adoptions per year
adopt_any |> count(year, wt = adopt) |> print(n = 24) 

adopt_any <- adopt_any |>
  mutate(
    # Option A MDG vs SDG era
    era = factor(if_else(year <= 2015, "MDG era (2000–2015)", "SDG era (2016–2023)")),
    # Option B three periods
    period3 = cut(year, breaks = c(1999, 2010, 2015, 2023),
                  labels = c("2000–2010", "2011–2015", "2016–2023")))

table(adopt_any$era, adopt_any$adopt)      
table(adopt_any$period3, adopt_any$adopt)

adopt_model <- adopt_any |>
  drop_na(adopt, aid_gni_lag, fh_new, female_lfp, era)

# country-years before and after
nrow(adopt_any); nrow(adopt_model)  
# adoptions before and after (39)
sum(adopt_any$adopt); sum(adopt_model$adopt)
# countries left
n_distinct(adopt_model$country_name)         

table(adopt_model$era, adopt_model$adopt)

# the country that drops out
setdiff(unique(adopt_any$country_name), unique(adopt_model$country_name))
# missing values per variable
adopt_any |>
  summarise(across(c(aid_gni_lag, fh_new, female_lfp), ~ sum(is.na(.x)))) 

adopt_any |>
  filter(is.na(aid_gni_lag)) |>
  count(country_name)

# double checking the working data
nrow(adopt_model); sum(adopt_model$adopt); n_distinct(adopt_model$country_name)

# Descriptive statistics 
describe(adopt_model$aid_gni_lag)

sort(adopt_model$aid_gni_lag)[1:5]
ggplot(adopt_model, aes(aid_gni_lag)) +
  geom_histogram(bins = 40) +
  labs(x = "Net ODA received, previous year (% of GNI)", y = "Country-years")

adopt_model <- adopt_model |>
  mutate(log_aid = log(aid_gni_lag + 1))

describe(adopt_model$log_aid)

ggplot(adopt_model, aes(log_aid)) +
  geom_histogram(bins = 40) +
  labs(x = "log(Net ODA received + 1)", y = "Country-years")

# Model 1: logistic regression 
logit_m1 <- glm(adopt ~ aid_gni_lag + fh_new + female_lfp + era, family = binomial, data = adopt_model)
summary(logit_m1)

# odds ratios with 95% confidence intervals
exp(cbind(OR = coef(logit_m1), confint.default(logit_m1)))
# p-value of the likelihood-ratio test
pchisq(5.36, df = 4, lower.tail = FALSE)  

# Model 1: logistic regression on transformed aid
logit_m1 <- glm(adopt ~ log_aid + fh_new + female_lfp + era,
                family = binomial, data = adopt_model)

summary(logit_m1)
exp(cbind(OR = coef(logit_m1), confint.default(logit_m1)))

# likelihood-ratio test against the empty model
pchisq(logit_m1$null.deviance - logit_m1$deviance,
       df = logit_m1$df.null - logit_m1$df.residual,
       lower.tail = FALSE)

# clustered standard error
coeftest(logit_m1, vcov = vcovCL(logit_m1, cluster = ~country_name))

# Centre log aid and political rights, so the main effects are interpretable
adopt_model <- adopt_model |>
  mutate(log_aid_c = log_aid - mean(log_aid),
         fh_c      = fh_new  - mean(fh_new))

# Model 1 with centred variables (same fit, interpretable at average values)
logit_m1c <- glm(adopt ~ log_aid_c + fh_c + female_lfp + era,
                 family = binomial, data = adopt_model)

# Model 2: adds the interaction
logit_m2 <- glm(adopt ~ log_aid_c * fh_c + female_lfp + era, family = binomial, data = adopt_model)

# clustered standard errors
coeftest(logit_m2, vcov = vcovCL(logit_m2, cluster = ~country_name))

# Odds ratios
exp(coef(logit_m2))

# Does the interaction improve the model? (likelihood-ratio test)
anova(logit_m1c, logit_m2, test = "Chisq")
AIC(logit_m1c, logit_m2)
BIC(logit_m1c, logit_m2)

# plot of predicted probabilities

mean_log_aid <- mean(adopt_model$log_aid)
mean_fh      <- mean(adopt_model$fh_new)

# aid from 0 to 40% of GNI, political rights at 2 (low), 4 (medium) and 6 (high)
grid <- expand_grid(aid = seq(0, 40, by = 1),
                    fh  = c(2, 4, 6)) |>
  mutate(log_aid_c  = log(aid + 1) - mean_log_aid,
         fh_c       = fh - mean_fh,
         female_lfp = mean(adopt_model$female_lfp),
         era        = factor("MDG era (2000–2015)", levels = levels(adopt_model$era)),
         country_name = "grid")

pred_int <- predictions(logit_m2, newdata = grid, vcov = vcovCL(logit_m2, cluster = ~country_name))

ggplot(pred_int, aes(aid, estimate, colour = factor(fh), fill = factor(fh))) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1) +
  labs(x = "Net ODA received, previous year (% of GNI)",
       y = "Predicted probability of quota adoption",
       colour = "Political rights", fill = "Political rights") +
  theme_minimal(base_family = "Times New Roman", base_size = 12)

# Model 1: logistic regression on strong quota

# Strong-quota dataset with the same variables as the main model
adopt_strong_model <- adopt_strong |>
  mutate(era     = factor(if_else(year <= 2015, "MDG era (2000–2015)", "SDG era (2016–2023)")),
         log_aid = log(aid_gni_lag + 1)) |>
  drop_na(adopt, log_aid, fh_new, female_lfp, era)

# Checks
nrow(adopt_strong_model)                    # country-years
sum(adopt_strong_model$adopt)               # adoptions (33 before removing missing values)
n_distinct(adopt_strong_model$country_name) # countries
table(adopt_strong_model$era, adopt_strong_model$adopt)

# Model 1, strong quota
logit_s1 <- glm(adopt ~ log_aid + fh_new + female_lfp + era,
                family = binomial, data = adopt_strong_model)
# clustered SEs
coeftest(logit_s1, vcov = vcovCL(logit_s1, cluster = ~country_name))
# odds ratios
exp(coef(logit_s1))                                                    

# Model fit
pchisq(logit_s1$null.deviance - logit_s1$deviance,
       df = logit_s1$df.null - logit_s1$df.residual, lower.tail = FALSE)
1 - logit_s1$deviance / logit_s1$null.deviance     


# Descriptive Statistics for the document 
# metric variables --> N, mean, SD, min, max, skewness, kurtosis
adopt_model |>
  select(aid_gni_lag, log_aid, fh_new, female_lfp) |>
  describe()

# categorical variables --> N and percentages
table(adopt_model$adopt)
round(prop.table(table(adopt_model$adopt)) * 100, 1)

table(adopt_model$era)
round(prop.table(table(adopt_model$era)) * 100, 1)

# descriptive statistics table 
# Table for metric variables
labels <- c(
  log_aid    = "Foreign aid, previous year (log of % of GNI + 1)",
  fh_new     = "Political rights (1 = least, 7 = most)",
  female_lfp = "Female labour force participation (% of women 15+)"
)

metric_table <- adopt_model |>
  summarise(across(names(labels),
                   list(N    = ~ sum(!is.na(.x)),
                        Mean = ~ mean(.x),
                        SD   = ~ sd(.x),
                        Min  = ~ min(.x),
                        Max  = ~ max(.x)),
                   .names = "{.col}__{.fn}")) |>
  pivot_longer(everything(), names_to = c("var", ".value"), names_sep = "__") |>
  mutate(Variable = labels[var],
         N        = as.character(N),
         across(c(Mean, SD, Min, Max), ~ sprintf("%.2f", .x))) |>
  select(Variable, N, Mean, SD, Min, Max)

ft_metric <- flextable(metric_table) |>
  theme_booktabs() |>
  align(j = 2:6, align = "right", part = "all") |>
  fontsize(size = 10, part = "all") |>
  autofit()

# Table for categorical variables
cat_table <- bind_rows(
  adopt_model |> count(Category = if_else(adopt == 1, "Adoption", "No adoption")) |>
    mutate(Variable = "Quota adoption"),
  adopt_model |> count(Category = as.character(era)) |>
    mutate(Variable = "Era")
) |>
  group_by(Variable) |>
  mutate(Percent = sprintf("%.1f%%", n / sum(n) * 100)) |>
  ungroup() |>
  mutate(N = as.character(n)) |>
  select(Variable, Category, N, Percent)

ft_cat <- flextable(cat_table) |>
  theme_booktabs() |>
  merge_v(j = "Variable") |>                       
  valign(j = "Variable", valign = "top") |>
  align(j = 3:4, align = "right", part = "all") |>
  fontsize(size = 10, part = "all") |>
  autofit()

# save
ft_metric
ft_cat
save_as_docx("Metric variables" = ft_metric,
             "Categorical variables" = ft_cat,
             path = "descriptives_tables_A2.docx")



# For the analysis part in the document (both models)

# Values for extra rows (from your earlier output)
mcf_m1 <- 1 - logit_m1c$deviance / logit_m1c$null.deviance
mcf_m2 <- 1 - logit_m2$deviance  / logit_m2$null.deviance

extra_rows <- data.frame(
  term      = c("Countries", "Adoptions", "LR test",
                "McFadden R²"),
  "Model 1" = c("64", "39", "χ²(4) = 8.09, p = 0.088 (vs. empty model)",
                sprintf("%.3f", mcf_m1)),
  "Model 2" = c("64", "39", "χ²(1) = 1.63, p = 0.202 (vs. Model 1)",
                sprintf("%.3f", mcf_m2)),
  check.names = FALSE)
attr(extra_rows, "position") <- c(13, 14, 15, 16)   

reg_ft <- modelsummary(
  list("Model 1" = logit_m1c, "Model 2" = logit_m2),
  exponentiate = TRUE,                       # odds ratios instead of log-odds
  vcov         = ~country_name,              # clustered standard errors
  statistic    = "conf.int",                 # 95% confidence intervals below the ORs
  stars        = c('+' = 0.1, '*' = 0.05, '**' = 0.01, '***' = 0.001),
  coef_map = c(
    "log_aid_c"              = "Foreign aid, previous year (log, centred)",
    "fh_c"                   = "Political rights (centred)",
    "log_aid_c:fh_c"         = "Foreign aid × political rights",
    "female_lfp"             = "Female labour force participation (%)",
    "eraSDG era (2016–2023)" = "SDG era (ref.: MDG era)",
    "(Intercept)"            = "Constant"),
  add_rows = extra_rows,
  gof_map  = data.frame(
    raw   = c("nobs", "bic"),
    clean = c("Country-years", "BIC"),
    fmt   = c(0, 1)),
  output = "flextable")

reg_ft <- reg_ft |>
  theme_booktabs() |>
  align(j = 2:3, align = "right", part = "all") |>
  hline(i = 16, border = officer::fp_border(width = 1)) |>   
  fontsize(size = 10, part = "all") |>
  autofit()

reg_ft
save_as_docx(reg_ft, path = "regression_table_A2.docx")


# Assumption check 
vif(logit_m2)    # Model 2, the model discussed in the section
vif(logit_m1c)   # Model 1, for comparison 

# Inluential cases nad outliers
diag_logit <- adopt_model |>
  mutate(fitted   = fitted(logit_m2),           
         std_res  = rstandard(logit_m2),         
         cooks    = cooks.distance(logit_m2),
         leverage = hatvalues(logit_m2),
         obs      = row_number(),
         label    = paste(country_name, year))

# Summary numbers
max(diag_logit$cooks)                          # highest Cook's distance
sum(diag_logit$cooks > 4 / nrow(diag_logit))   # observations above the 4/n line
sum(abs(diag_logit$std_res) > 3)               # residuals beyond ±3

# The 10 most influential observations
diag_logit |>
  arrange(desc(cooks)) |>
  select(label, adopt, fitted, aid_gni_lag, fh_new, std_res, cooks) |>
  head(10)

# Plot: Cook's distance, 3 most influential observations labelled
top3 <- diag_logit |> slice_max(cooks, n = 3)

ggplot(diag_logit, aes(obs, cooks)) +
  geom_segment(aes(xend = obs, yend = 0), linewidth = 0.3) +
  geom_hline(yintercept = 4 / nrow(diag_logit), linetype = "dashed") +
  geom_text(data = top3, aes(label = label), family = "Times New Roman",
            size = 3.5, vjust = -0.5, check_overlap = TRUE) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Observation number", y = "Cook's distance") +
  scale_x_continuous(expand = expansion(mult = c(0.25, 0.05))) +
  theme_minimal(base_family = "Times New Roman", base_size = 12)
ggsave("cooks_A2.png", width = 16, height = 10, units = "cm", dpi = 300)

# robustness check: re-estimating Model 2 without the three most influential observations
top3_labels <- c("Somalia 2012", "Central African Republic 2016", "Sao Tome and Principe 2021")

logit_m2_rob <- update(logit_m2, data = filter(diag_logit, !label %in% top3_labels))

coeftest(logit_m2_rob, vcov = vcovCL(logit_m2_rob, cluster = ~country_name))
exp(coef(logit_m2_rob))

# same for Model 1, to see wheter it gives the same effect
logit_m1_rob <- update(logit_m1c, data = filter(diag_logit, !label %in% top3_labels))
coeftest(logit_m1_rob, vcov = vcovCL(logit_m1_rob, cluster = ~country_name))






