#=====================================================================================================================
## NHANES 2017-2018 Results: Sleep Quality by Alcohol Use, BMI, Activity Levels, Diet Quality, and Blood Pressure
#=====================================================================================================================
# Analysis Steps:
# 1. Install packages
# 2. Read in NHANES data files
# 3. Manually load and read in USDA FPED data files
# 4. Calculate HEI-2020 score to determine diet quality
# 5. Select/re-code key variables from each file
# 6. Merge all data sets
# 7. Survey design object
# 8. Descriptive statistics (weighted)
# 9. Survey-weighted ordinal logistic regression
# 10. Odds ratios and 95% CIs
# 10b. Supporting analysis (BMI/SBP splines vs linear) 
# 11. Proportional odds assumption check (Brant Test approximation)
# 12. Forest plot of odds ratios
# 13. Spline visualization (pred prob with 95% bands for BMI/SBP)
# 14. Tables for summary outputs (exported to Word and CSV)
# Notes for multi-cycle analysis
#======================================================================================================================

#======================================================================================================================

#----------------------------------------------------------------------------------------------------------------------
# 1. Install packages
#----------------------------------------------------------------------------------------------------------------------

packages <- c(
  "nhanesA",
  "haven",
  "dplyr",
  "survey",
  "splines",
  "ggplot2",
  "broom",
  "tidyr"
)

new_packages <- packages[!(packages %in% installed.packages()[, "Package"])]
if (length(new_packages)) install.packages(new_packages)

lapply(packages, library, character.only = TRUE)
select <- dplyr::select
filter <- dplyr::filter

setwd("C:/Users/arian/OneDrive/Documents/Data Projects/NHANES")

# Check conflicts:
conflicts(detail = TRUE)[["select"]]

#----------------------------------------------------------------------------------------------------------------------
# 2. Read in NHANES data files
#----------------------------------------------------------------------------------------------------------------------

demog = nhanes("DEMO_J") #demographic data
alcohol = nhanes("ALQ_J") #alcohol use
bodymsmt = nhanes("BMX_J") #body measurements and bmi
physactv = nhanes("PAQ_J") #physical activity
bp = nhanes("BPX_J") #blood pressures
sleep = nhanes("SLQ_J") #sleep disorders

#strip labels from dataframe
sleep <- haven::zap_labels(sleep)

##data quality check
cat("Rows in each file:\n")
sapply(list(demog, alcohol, bodymsmt, physactv, bp, sleep), nrow)


##Use DATA INGEST method below if needed to download NHANES directly from machine
#-------------------------------------------------------------------------------
## DATA INGEST
#-------------------------------------------------------------------------------
## Define source directory path
#sdpath <- "C:/Users/arian/OneDrive/Documents/Data Projects/NHANES/2017_18_Data/"

## Define list of source xpt files in directory path
#files <- c(
#  demog    = "DEMO_J.xpt",
#  dietday1 = "DR1IFF_J.xpt",
#  dietday2 = "DR2IFF_J.xpt",
#  bp       = "BPX_J.xpt",
#  bodymsmt = "BMX_J.xpt",
#  HDL      = "HDL_J.xpt",
#  LDL      = "TRIGLY_J.xpt",
#  TCHOL    = "TCHOL_J.xpt",
#  VITD     = "VID_J.xpt",
#  physactv = "PAQ_J.xpt",
#  alcohol  = "ALQ_J.xpt",
#  sleep    = "SLQ_J.xpt"
#)

##data quality check
# cat("Rows in each file:\n")
# sapply(list(sleep, alcohol, bodymsmt, activity, bp, demog), nrow)

#----------------------------------------------------------------------------------------------------------------------
# 3. Manually load and read in USDA FPED data files
#----------------------------------------------------------------------------------------------------------------------

# Download manually from:
#   https://www.ars.usda.gov/northeast-area/beltsville-md-bhnrc/beltsville-human-nutrition-research-center/food-surveys-research-group/docs/fped-databases/
#
# File: fped_dr1tot_1718.sas7bdat  (Day 1 totals per person, 2017-2018) -- may need to run .exe to extract file to directory path
#
# Local path:
fped_path <- "C:/Users/arian/OneDrive/Documents/Data Projects/NHANES/2017_18_Data/USDA_FPED/fped_dr1tot_1718.sas7bdat"

fped <- read_sas(fped_path)

# Standardize SEQN to integer for merging:
fped <- fped %>% mutate(SEQN = as.integer(SEQN))

# Data quality check:
cat("FPED rows:", nrow(fped), "\n")
cat("FPED columns:", ncol(fped), "\n")
cat(names(fped), sep = "\n")

#----------------------------------------------------------------------------------------------------------------------
# 4. Calculate HEI-2020 score to determine diet quality
#----------------------------------------------------------------------------------------------------------------------

## DESCRIPTION:
# HEI-2020 has 13 components (9 adequacy, 4 moderation), max score = 100.
# Each component is scored per 1,000 kcal of total energy intake.
#
# Energy comes from NHANES Total Nutrient file (DR1TOT_J):
diet_tot <- nhanes("DR1TOT_J")   # Day 1 total nutrient intakes

diet_tot <- diet_tot %>%
  select(SEQN, DR1TKCAL) %>%       # DR1TKCAL = total energy (kcal), Day 1
  mutate(SEQN = as.integer(SEQN))

# Merge FPED with energy:
fped_energy <- fped %>%
  left_join(diet_tot, by = "SEQN") %>%
  mutate(energy_1000kcal = DR1TKCAL / 1000)   # denominator for density

# -- HEI-2020 Component Scoring Function --------------------------------------
# Arguments:
#   x        = component intake (density or ratio)
#   min_std  = minimum standard (score = 0)
#   max_std  = maximum standard (score = max_points)
#   max_pts  = maximum points for this component
#   moderation = TRUE if higher intake = worse (moderation components)

# Define function:
score_component <- function(x, min_std, max_std, max_pts, moderation = FALSE) {
  if (!moderation) {
    # Adequacy: score increases with intake
    score <- max_pts * (x - min_std) / (max_std - min_std)
  } else {
    # Moderation: score decreases with intake
    score <- max_pts * (max_std - x) / (max_std - min_std)
  }
  # Clamp to [0, max_pts]
  score <- pmax(0, pmin(max_pts, score))
  return(score)
}

# -- Calculate all 13 HEI-2020 components -------------------------------------
# FPED variable names for 2017-2018:
#   DR1T_F_TOTAL      = Total fruits (cup eq)
#   DR1T_F_CITMLB     = Citrus/melons/berries (cup eq)
#   DR1T_F_OTHER      = Other whole fruits (cup eq)
#   DR1T_V_TOTAL      = Total vegetables (cup eq)
#   DR1T_V_DRKGR      = Dark green vegetables (cup eq)
#   DR1T_V_LEGUMES    = Beans & peas as vegetables (cup eq)
#   DR1T_G_WHOLE      = Whole grains (oz eq)
#   DR1T_G_REFINED    = Refined grains (oz eq)
#   DR1T_D_TOTAL      = Total dairy (cup eq)
#   DR1T_PF_TOTAL     = Total protein foods (oz eq)
#   DR1T_PF_SEAFD_HI  = High omega-3 seafood (oz eq)
#   DR1T_PF_SEAFD_LOW = Low omega-3 seafood (oz eq)
#   DR1T_PF_LEGUMES   = Beans & peas as protein (oz eq)
#   DR1T_PF_NUTSDS    = Nuts & seeds (oz eq)
#   DR1T_ADD_SUGARS   = Added sugars (tsp eq)
#   DR1T_OILS         = Oils (grams)
#   DR1T_SOLID_FATS   = Solid fats (grams)
#   DR1TSFAT          = Saturated fat (g) — from DR1TOT_J, not FPED
#   DR1TSODI          = Sodium (mg)       — from DR1TOT_J

# Collect saturated fat and sodium from total nutrient file
nutrients <- nhanes("DR1TOT_J") %>%
  select(SEQN, DR1TKCAL, DR1TSFAT, DR1TMFAT, DR1TPFAT, DR1TSODI) %>%
  mutate(SEQN = as.integer(SEQN))

# Calculate HEI scores for each SEQN to be joined back to larger data set (diet quality)

hei_data <- fped_energy %>%
  left_join(nutrients, by = "SEQN", suffix = c("", "_nut")) %>%
  mutate(
    # Densities (per 1,000 kcal)
    d_total_fruit     = DR1T_F_TOTAL    / energy_1000kcal,
    d_whole_fruit     = (DR1T_F_CITMLB + DR1T_F_OTHER) / energy_1000kcal,
    d_total_veg       = DR1T_V_TOTAL    / energy_1000kcal,
    d_greens_beans    = (DR1T_V_DRKGR + DR1T_V_LEGUMES) / energy_1000kcal,
    d_whole_grains    = DR1T_G_WHOLE    / energy_1000kcal,
    d_dairy           = DR1T_D_TOTAL    / energy_1000kcal,
    d_total_protein   = DR1T_PF_TOTAL   / energy_1000kcal,
    d_seafood_plant   = (DR1T_PF_SEAFD_HI + DR1T_PF_SEAFD_LOW +
                           DR1T_PF_NUTSDS + DR1T_PF_LEGUMES) / energy_1000kcal,
    # Fatty acids ratio (PUFA + MUFA) / SFA  — uses saturated fat from nutrients
    fatty_acids_ratio = ifelse(DR1TSFAT > 0,
                               (DR1TPFAT + DR1TMFAT) / DR1TSFAT,
                               NA_real_),
    d_refined_grains  = DR1T_G_REFINED  / energy_1000kcal,
    d_sodium          = DR1TSODI        / DR1TKCAL,        # mg per kcal
    d_added_sugars    = DR1T_ADD_SUGARS / energy_1000kcal, # tsp eq per 1,000 kcal
    d_sat_fat         = DR1TSFAT / DR1TKCAL * 100          # % of calories from sat fat
  ) %>%
  
  # -- Score each component (HEI-2020 standards) ------------------------------
mutate(
  # ADEQUACY components (higher = better)
  hei_total_fruit    = score_component(d_total_fruit,   0, 0.8,  5),
  hei_whole_fruit    = score_component(d_whole_fruit,   0, 0.4,  5),
  hei_total_veg      = score_component(d_total_veg,     0, 1.1,  5),
  hei_greens_beans   = score_component(d_greens_beans,  0, 0.2,  5),
  hei_whole_grains   = score_component(d_whole_grains,  0, 1.5, 10),
  hei_dairy          = score_component(d_dairy,         0, 1.3, 10),
  hei_total_protein  = score_component(d_total_protein, 0, 2.5,  5),
  hei_seafood_plant  = score_component(d_seafood_plant, 0, 0.8,  5),
  hei_fatty_acids    = score_component(fatty_acids_ratio, 1.2, 2.5, 10),
  
  # MODERATION components (lower = better)
  hei_refined_grains = score_component(d_refined_grains, 1.8, 4.3, 10, moderation = TRUE),
  hei_sodium         = score_component(d_sodium,       1.1, 2.0, 10, moderation = TRUE),
  hei_added_sugars   = score_component(d_added_sugars, 6.5, 26.0, 10, moderation = TRUE),
  hei_sat_fat        = score_component(d_sat_fat,       8,  16,  10, moderation = TRUE)
) %>%
  
  # -- Sum all components to get total HEI-2020 score (0-100) ----------------
mutate(
  HEI2020 = rowSums(
    select(., hei_total_fruit, hei_whole_fruit, hei_total_veg, hei_greens_beans,
           hei_whole_grains, hei_dairy, hei_total_protein, hei_seafood_plant,
           hei_fatty_acids, hei_refined_grains, hei_sodium, hei_added_sugars,
           hei_sat_fat),
    na.rm = FALSE   # set TRUE if you want to score despite missing components
  )
) %>%
  select(SEQN, HEI2020, WTDRD1)   # WTDRD1 = Day 1 dietary recall weight (from FPED file)

#Data summary:
cat("HEI-2020 score summary:\n")
summary(hei_data$HEI2020)

# -----------------------------------------------------------------------------
# 5. Select/re-code key variables from each file
# -----------------------------------------------------------------------------

# -- Sleep (outcome) ----------------------------------------------------------
# SLQ120: How often do you feel overly sleepy during the day?
#   0 = Never, 1 = Rarely (1/month), 2 = Sometimes (2-4/month),
#   3 = Often (5-15/month), 4 = Almost always (16-30/month)
#   NOTE: we drop 'Don't know' answers from the refactored variable here
sleep_clean <- sleep %>%
  select(SEQN, SLQ120) %>%
  mutate(
    sleep_quality = factor(SLQ120,
                           levels = c("Almost always - 16-30 times a month",
                                      "Often- 5-15 times a month",
                                      "Sometimes - 2-4 times a month",
                                      "Rarely - 1 time a month",
                                      "Never"),
                           ordered = TRUE)
  )%>%
  filter(!is.na(sleep_quality))

## Check what values actually exist in the raw data
# table(sleep$SLQ120, useNA = "always")
# class(sleep$SLQ120)
# str(sleep$SLQ120)
# head(sleep$SLQ120)

# -- Alcohol ------------------------------------------------------------------
# ALQ130: Avg # drinks on the days the person drank, past 12 months
# SKIP PATTERN: ALQ130 is only asked of people who drank in the past 12 months.
#   ALQ111 = 2 ("No", never had a drink in life) skips the rest of the section
#   ALQ121 = 0 ("Never in the last year") skips past ALQ130
# so ALQ130 is NA for non-drinkers. They are recoded to 0 below so complete.cases() 
# doesn't drop them.
# Refused (777) / Don't know (999) stay NA.
# The as.character() comparisons match either the text labels nhanesA returns
# ("No", "Never in the last year") or the raw numeric codes (2, 0).
# Check with: table(alcohol$ALQ111, useNA = "always"); table(alcohol$ALQ121, useNA = "always")

alcohol_clean <- alcohol %>%
  select(SEQN, ALQ111, ALQ121, ALQ130) %>%
  mutate(
    SEQN           = as.integer(SEQN),
    never_drinker  = as.character(ALQ111) %in% c("No", "2"),
    no_drink_12mo  = as.character(ALQ121) %in% c("Never in the last year", "0"),
    drinks_per_day = case_when(
      never_drinker | no_drink_12mo ~ 0,
      ALQ130 %in% c(777, 999)       ~ NA_real_,
      TRUE                          ~ as.numeric(as.character(ALQ130))
    )
  ) %>%
  select(SEQN, drinks_per_day)

# -- BMI ----------------------------------------------------------------------
bodymsmt_clean <- bodymsmt %>%
  select(SEQN, BMXBMI) %>%
  mutate(
    SEQN = as.integer(SEQN),
    bmi = BMXBMI
  )


# -- Physical Activity --------------------------------------------------------
# PAD680: Minutes of sedentary activity (proxy for low activity)
# PAD675: Minutes of MODERATE recreational activity on a typical activity day
#   (NOTE: PAD660 is VIGOROUS recreational minutes; an earlier version of this
#    script used PAD660 here by mistake.)
# SKIP PATTERN: PAD675 is only asked if PAQ665 = 1 ("Yes", does any moderate
#   recreational activity in a typical week). PAQ665 = 2 ("No") skips to PAD680,
#   so PAD675 is NA for people who don't do it. Those are recoded to 0 below. 
# Refused/Don't know on PAQ665 and 7777/9999 on PAD675 stay NA.
# mod_activity_min is minutes on a typical activity day, not minutes per week.
# Check with: table(physactv$PAQ665, useNA = "always")

physactv_clean <- physactv %>%
  select(SEQN, PAQ665, PAD675, PAD680) %>%
  mutate(
    SEQN             = as.integer(SEQN),
    no_mod_rec       = as.character(PAQ665) %in% c("No", "2"),
    mod_activity_min = case_when(
      no_mod_rec                  ~ 0,
      PAD675 %in% c(7777, 9999)   ~ NA_real_,
      TRUE                        ~ as.numeric(as.character(PAD675))
    ),
    sedentary_min    = ifelse(PAD680 %in% c(7777, 9999), NA, PAD680)
  ) %>%
  select(SEQN, mod_activity_min, sedentary_min)

# -- Blood Pressure -----------------------------------------------------------
# BPXSY1-4: Systolic readings (average the valid ones)
# BPXDI1-4: Diastolic readings
bp_clean <- bp %>%
  select(SEQN, BPXSY1, BPXSY2, BPXSY3, BPXDI1, BPXDI2, BPXDI3) %>%
  mutate(
    SEQN = as.integer(SEQN),
    sbp = rowMeans(cbind(BPXSY1, BPXSY2, BPXSY3), na.rm = TRUE),
    dbp = rowMeans(cbind(BPXDI1, BPXDI2, BPXDI3), na.rm = TRUE)
  ) %>%
  select(SEQN, sbp, dbp)

# -- Demographics (survey weights) --------------------------------------------
demog_clean <- demog %>%
  select(SEQN, RIDAGEYR, RIAGENDR, RIDRETH3,
         INDFMPIR,           # Income-to-poverty ratio
         WTMEC2YR,           # 2-year MEC exam weight (NOT used in the model; WTDRD1 is, see Section 7)
         SDMVPSU,            # Primary sampling unit
         SDMVSTRA) %>%           # Stratum
  
  mutate(
    SEQN    = as.integer(SEQN),
    age     = RIDAGEYR,
    sex     = factor(RIAGENDR, levels = c("Male", "Female")),
    # RIDRETH3 arrives as text labels (nhanesA) or numeric codes 1-7 (no code 5).
    # Map either form explicitly; the NHANES label for code 7 is
    # "Other Race - Including Multi-Racial", which must be matched exactly.
    race    = factor(
      case_when(
        as.character(RIDRETH3) %in% c("1", "Mexican American")      ~ "Mexican American",
        as.character(RIDRETH3) %in% c("2", "Other Hispanic")       ~ "Other Hispanic",
        as.character(RIDRETH3) %in% c("3", "Non-Hispanic White")    ~ "Non-Hispanic White",
        as.character(RIDRETH3) %in% c("4", "Non-Hispanic Black")    ~ "Non-Hispanic Black",
        as.character(RIDRETH3) %in% c("6", "Non-Hispanic Asian")    ~ "Non-Hispanic Asian",
        as.character(RIDRETH3) %in% c("7", "Other Race - Including Multi-Racial") ~ "Other/Multi",
        TRUE ~ NA_character_),
      levels = c("Mexican American", "Other Hispanic",
                 "Non-Hispanic White", "Non-Hispanic Black",
                 "Non-Hispanic Asian", "Other/Multi")),
    poverty = INDFMPIR
  ) %>%
  select(SEQN, age, sex, race, poverty,
         WTMEC2YR, SDMVPSU, SDMVSTRA)

# Sanity check: every adult should have a race category (NA count should be 0).
print(table(demog$RIDRETH3, useNA = "ifany"))
print(table(demog_clean$race, useNA = "ifany"))

# -----------------------------------------------------------------------------
# 6. MERGE ALL DATASETS ON SEQN
# -----------------------------------------------------------------------------

analytic <- sleep_clean %>%
  left_join(alcohol_clean,  by = "SEQN") %>%
  left_join(bodymsmt_clean,      by = "SEQN") %>%
  left_join(physactv_clean, by = "SEQN") %>%
  left_join(bp_clean,       by = "SEQN") %>%
  left_join(hei_data,       by = "SEQN") %>%
  left_join(demog_clean,     by = "SEQN") %>%
  
  # Restrict to adults 18+ (sleep questions)
  filter(age >= 18) %>%
  
  # Drop rows with missing outcome or weights
  # WTDRD1 = 0 for people without a reliable Day 1 dietary recall, so this also
  # restricts to people with a valid HEI-2020 score
  filter(!is.na(sleep_quality), !is.na(WTDRD1), WTDRD1 > 0) %>%
  
  # Complete cases for model predictors (or use multiple imputation instead)
  filter(complete.cases(drinks_per_day, bmi, mod_activity_min,
                        HEI2020, sbp, age, sex, race, poverty))
# drop empty factor levels 
analytic <- analytic %>%
  mutate(race = droplevels(race))

cat("Original/cleaned sample size:", nrow(sleep_clean), "\n")
cat("Analytic sample size:", nrow(analytic), "\n")

#NOTE: steps above reduce sample size from >6000 to 4104: investigate validity of sampsi

# -----------------------------------------------------------------------------
# 7. SURVEY DESIGN OBJECT
# -----------------------------------------------------------------------------
# NHANES uses a stratified, multistage cluster design.
# nest = TRUE handles strata that appear in only one PSU.

nhanes_design <- svydesign(
  id      = ~SDMVPSU,
  strata  = ~SDMVSTRA,
  weights = ~WTDRD1,   # Day 1 dietary weight: required because HEI-2020 comes from the Day 1 recall.
  # It covers MEC-examined people with a reliable Day 1 recall, i.e. the
  # smallest subpopulation among the variables used (sleep, BMI, BP, diet).
  data    = analytic,
  nest    = TRUE
)

cat("Survey design created.\n")
cat("Effective N:", sum(weights(nhanes_design)), "\n")

# -----------------------------------------------------------------------------
# 8. DESCRIPTIVE STATISTICS (WEIGHTED)
# -----------------------------------------------------------------------------

cat("\n--- Weighted Descriptive Statistics ---\n")

# Continuous variables
cont_vars <- c("drinks_per_day", "bmi", "mod_activity_min",
               "HEI2020", "sbp", "dbp", "age")

for (v in cont_vars) {
  m <- svymean(as.formula(paste0("~", v)), nhanes_design, na.rm = TRUE)
  cat(sprintf("%-20s Mean = %.2f\n", v, coef(m)))
}

# Sleep quality distribution
cat("\nSleep quality distribution (weighted %):\n")
print(svytable(~sleep_quality, nhanes_design) |> prop.table() |> round(3))

# -----------------------------------------------------------------------------
# 9. SURVEY-WEIGHTED ORDINAL LOGISTIC REGRESSION (svyolr)
# -----------------------------------------------------------------------------
# svyolr() from the survey package fits a proportional odds model
# accounting for the complex survey design.
#
# BMI and systolic BP evaluated as linear terms. They were first modeled with natural
# splines (ns(x, df = 3)) to allow for nonlinearity, but this method seems 
# unnecessary for significance and difficult to evaluate alongside other model terms. 
# The code for those tests is kept, commented out, in Section 10b (tests) and Section 13 (plots with bands).
# Linearity decision: no clear evidence of curvature for either variable, and the linear
# term is simpler and more powerful (1 df instead of 3), so both are linear in model.
# Caveats: choosing the linear form because a nonlinearity test was not
# significant is a data-driven decision, and the BMI nonlinearity p was borderline
# (0.0555) with low power (2 and 14 df). Best practice is to report the p-value, and treat the spline
# curves (Section 13) as a sensitivity analysis.

model <- svyolr(
  sleep_quality ~
    drinks_per_day +              # Alcohol use
    bmi +                         # BMI (linear)
    mod_activity_min +            # Physical activity
    HEI2020 +                     # Diet quality
    sbp +                         # Systolic BP (linear)
    # Covariates
    age +
    sex +
    race +
    poverty,
  design = nhanes_design
)

cat("\n--- Model Summary ---\n")
print(summary(model))

# -- Original spline specification (only use w/splines; not linear terms) --
# Needed to reproduce the joint and nonlinearity tests in Section 10b.
# To run: select these lines and uncomment (Ctrl+Shift+C in RStudio).

# model_spline <- svyolr(
#   sleep_quality ~
#     drinks_per_day +              # Alcohol use
#     ns(bmi, df = 3) +             # BMI (nonlinear)
#     mod_activity_min +            # Physical activity
#     HEI2020 +                     # Diet quality
#     ns(sbp, df = 3) +             # Systolic BP (nonlinear)
#     # Covariates
#     age +
#     sex +
#     race +
#     poverty,
#   design = nhanes_design
# )

# -----------------------------------------------------------------------------
# 10. ODDS RATIOS WITH 95% CONFIDENCE INTERVALS
# -----------------------------------------------------------------------------

# Inference uses the t distribution with the survey design degrees of freedom
# (number of PSUs - number of strata; 15 here) instead of the normal
# distribution. With so few design df, the normal approximation gives CIs that
# are too narrow (critical value ~2.13 vs 1.96) and p-values that are too small.
#
# Coefficients and design-based variance come straight from the svyolr object:
#   coef(model) = slope coefficients and the cutpoints/thresholds (names containing
#                 "|"), all on the log-odds scale; the cutpoints are dropped below
#   vcov(model) = design-based covariance matrix

df_design <- degf(nhanes_design)
t_crit    <- qt(0.975, df_design)

b  <- coef(model)
se <- sqrt(diag(vcov(model)))
stopifnot(all(names(b) %in% names(se)))   # fail-safe if vcov names don't align
se <- se[names(b)]

or_table <- tibble::tibble(
  term      = names(b),
  estimate  = unname(b),
  std.error = unname(se)
) %>%
  mutate(
    OR      = exp(estimate),
    CI_low  = exp(estimate - t_crit * std.error),
    CI_high = exp(estimate + t_crit * std.error),
    p.value = 2 * pt(abs(estimate / std.error), df = df_design, lower.tail = FALSE)
  ) %>%
  filter(!grepl("\\|", term)) %>%   # remove threshold/cutpoint rows (not ORs)
  select(term, OR, CI_low, CI_high, p.value)

cat("\nInference uses t distribution with", df_design, "design df (critical value =",
    round(t_crit, 3), ")\n")

cat("\n--- Odds Ratios (exponentiated) ---\n")
print(or_table, n = Inf)


# # -----------------------------------------------------------------------------
# # 10b. SUPPORTING ANALYSIS (COMMENTED OUT): 
# # Evaluates whether splines for BMI / SBP are needed
# # -----------------------------------------------------------------------------
# # These tests justified the linear BMI and SBP terms in Section 9. Results from the
# # last run are recorded in the Section 9 comments. To reproduce, first uncomment
# # model_spline in Section 9, then uncomment this block (select, Ctrl+Shift+C).
# # Needs df_design and t_crit from Section 10 above.
# # Contents: (1) joint tests of the spline terms, (2) nonlinearity tests,
# #           (3) refit with a single linear BMI term (spline SBP) and OR.
# 
# # # -- Joint (omnibus) tests for the spline terms --------------------------------
# # # Background: BMI and SBP each enter the model as 3 spline basis columns, e.g.
# # # ns(bmi, df = 3)1, 2 and 3. Those coefficients and their p-values describe
# # # pieces of a curve, not the full effect of BMI, so they should not be read individually.
# # # Ideal to determine whether all 3 terms together are zero.
# # #
# # # Solution: Design-based Wald test of H0: all spline coefficients for the variable = 0,
# # # converted to an F statistic using the survey design df (Korn-Graubard adjustment,
# # # as in Stata's svy: test). With q terms the F has q numerator df and
# # # (design df - q + 1) denominator df; here 3 and 13.
# # #
# # # Interpretation guide: 
# # #   * p < 0.05: evidence that the variable is associated with daytime sleepiness
# # #     overall (linear or nonlinear), holding the other predictors constant.
# # #     The test does not indicate shape/direction of the association;
# # #     for that, refer to predicted-probability plot in Section 13.
# # #   * p >= 0.05: no clear evidence of an association. With only 15 design df and
# # #     3 terms, the test has limited power, so interpret with caution. 
# # #   * This is a test of any association. It does not test nonlinearity (that would
# # #     compare the spline model with a model using a single linear term).
# # #   * The F value is less important than the p-value; the individual spline
# # #     rows above (e.g. p = 0.005 for ns(bmi)1) should be ignored in favor of
# # #     these results.
# 
# # joint_wald_test <- function(model, label, pattern, ddf) {
# #   b   <- coef(model)
# #   V   <- vcov(model)
# #   idx <- names(b)[grepl(pattern, names(b), fixed = TRUE)]
# #   q   <- length(idx)
# #   stopifnot(q > 0)
# #   bt  <- b[idx]
# #   Vt  <- V[idx, idx, drop = FALSE]
# #   W   <- as.numeric(t(bt) %*% solve(Vt, bt))     # Wald chi-square statistic
# #   F_stat <- W * (ddf - q + 1) / (ddf * q)        # design-df adjusted F
# #   tibble::tibble(
# #     variable = label,
# #     n_terms  = q,
# #     F        = F_stat,
# #     df_num   = q,
# #     df_den   = ddf - q + 1,
# #     p.value  = pf(F_stat, q, ddf - q + 1, lower.tail = FALSE)
# #   )
# # }
# 
# # spline_tests <- dplyr::bind_rows(
# #   joint_wald_test(model_spline, "BMI",         "ns(bmi", df_design),
# #   joint_wald_test(model_spline, "Systolic BP", "ns(sbp", df_design)
# # )
# 
# # cat("\n--- Joint tests for spline terms (design-based F test) ---\n")
# # print(spline_tests, n = Inf)
# 
# 
# ## --- Nonlinearity tests (evaluate whether straight line is adequate for model)
# ## ------------------------------------------------------------------------------
# ## The joint test above asks "is there any association?". This asks a different
# ## question: "is the association curved, or would a single linear term do?"
# ##
# ## A natural spline contains straight lines as a special case. A line
# ## corresponds to spline coefficients proportional to a fixed vector (gamma) that
# ## reproduces x itself from the basis. So H0 "linear" means beta is proportional
# ## to gamma, which is p - 1 = 2 contrasts (L %*% beta = 0). This is a design-based
# ## Wald test of those contrasts, converted to an F with the design df.
# ## No extra model is needed. Numerator df = 2, denominator df = design df - 1 = 14.
# ##
# ## Interpretation guide:
# ##   * p < 0.05: the curve departs from a straight line. Report the shape
# ##     (Section 13 plot) rather than a single linear OR.
# ##   * p >= 0.05: no evidence against linearity. A single linear term is a
# ##     reasonable summary, and it uses 1 df instead of 3, so it is more powerful.
# ##     Report the linear OR below as the primary result; keep the spline plot as
# ##     supporting evidence.
# ##   * Power is limited (2 and 14 df), so p >= 0.05 does not prove linearity.
# 
# # nonlinearity_test <- function(model, label, x, basis, pattern, ddf) {
# #   b   <- coef(model)
# #   V   <- vcov(model)
# #   idx <- names(b)[grepl(pattern, names(b), fixed = TRUE)]
# #   p   <- length(idx)
# #   B   <- matrix(as.numeric(basis), nrow = nrow(basis))
# #   stopifnot(p == ncol(B), p >= 2)
# #   # coefficients that make the spline reproduce a straight line: x = c + B %*% gamma
# #   fit <- lm(x ~ B)
# #   stopifnot(max(abs(resid(fit))) < 1e-6)       # confirms the basis was rebuilt correctly
# #   gam <- unname(coef(fit)[-1])
# #   # (p - 1) x p contrasts that equal zero exactly when beta is proportional to gamma
# #   L   <- t(qr.Q(qr(matrix(gam, ncol = 1)), complete = TRUE)[, -1, drop = FALSE])
# #   bt  <- b[idx]
# #   Vt  <- V[idx, idx, drop = FALSE]
# #   Lb  <- L %*% bt
# #   W   <- as.numeric(t(Lb) %*% solve(L %*% Vt %*% t(L), Lb))
# #   q   <- nrow(L)
# #   F_stat <- W * (ddf - q + 1) / (ddf * q)
# #   tibble::tibble(
# #     variable = label,
# #     F        = F_stat,
# #     df_num   = q,
# #     df_den   = ddf - q + 1,
# #     p.value  = pf(F_stat, q, ddf - q + 1, lower.tail = FALSE)
# #   )
# # }
# 
# # nonlin_tests <- dplyr::bind_rows(
# #   nonlinearity_test(model_spline, "BMI",         analytic$bmi, ns(analytic$bmi, df = 3), "ns(bmi", df_design),
# #   nonlinearity_test(model_spline, "Systolic BP", analytic$sbp, ns(analytic$sbp, df = 3), "ns(sbp", df_design)
# # )
# 
# # cat("\n--- Nonlinearity tests (H0: relationship is a straight line) ---\n")
# # print(nonlin_tests, n = Inf)
# 
# # # -- Single linear BMI term ----------------------------------------------------
# # # Refit with BMI as one linear term (systolic BP kept as a spline). If the
# # # nonlinearity test above is not significant, this is the more powerful and
# # # simpler summary of the BMI association.
# 
# # model_lin <- svyolr(
# #   sleep_quality ~
# #     drinks_per_day + bmi + mod_activity_min + HEI2020 +
# #     ns(sbp, df = 3) + age + sex + race + poverty,
# #   design = nhanes_design
# # )
# 
# # b_bmi  <- unname(coef(model_lin)["bmi"])
# # se_bmi <- sqrt(vcov(model_lin)["bmi", "bmi"])
# # bmi_sd <- sqrt(as.numeric(svyvar(~bmi, nhanes_design)))
# 
# # bmi_linear <- tibble::tibble(
# #   term  = c("BMI (per 1 kg/m2)", sprintf("BMI (per 1 SD = %.1f kg/m2)", bmi_sd)),
# #   scale = c(1, bmi_sd)
# # ) %>%
# #   mutate(
# #     OR      = exp(b_bmi * scale),
# #     CI_low  = exp((b_bmi - t_crit * se_bmi) * scale),
# #     CI_high = exp((b_bmi + t_crit * se_bmi) * scale),
# #     p.value = 2 * pt(abs(b_bmi / se_bmi), df = df_design, lower.tail = FALSE)
# #   ) %>%
# #   select(term, OR, CI_low, CI_high, p.value)
# 
# # cat("\n--- Linear BMI term (OR < 1 = more daytime sleepiness at higher BMI) ---\n")
# # print(bmi_linear, n = Inf)
# 
# # -----------------------------------------------------------------------------
# # 11. PROPORTIONAL ODDS ASSUMPTION CHECK (Brant Test approximation)
# # -----------------------------------------------------------------------------
# # svyolr does not support a direct Brant test, but can fit separate
# # binary logistic models at each cut-point and compare coefficients visually.
# 
# thresholds <- levels(analytic$sleep_quality)[-length(levels(analytic$sleep_quality))]
# 
# binary_ors <- lapply(seq_along(thresholds), function(i) {
#   cutlabel <- thresholds[i]
#   analytic_bin <- analytic %>%
#     mutate(
#       sleep_bin = as.integer(sleep_quality) > i
#     )
#   design_bin <- svydesign(
#     id = ~SDMVPSU, strata = ~SDMVSTRA,
#     weights = ~WTDRD1, data = analytic_bin, nest = TRUE
#   )
#   m <- svyglm(sleep_bin ~ drinks_per_day + bmi + mod_activity_min +
#                 HEI2020 + sbp + age + sex,
#               design = design_bin, family = quasibinomial())
#   data.frame(
#     cutpoint = cutlabel,
#     term     = names(coef(m)),
#     OR       = exp(coef(m))
#   )
# })
# 
# po_check <- do.call(rbind, binary_ors) %>%
#   filter(term != "(Intercept)")
# 
# cat("\n--- Proportional Odds Check: ORs by cut-point ---\n")
# cat("(Coefficients should be similar across cut-points)\n")
# print(po_check)
# 
# # -----------------------------------------------------------------------------
# # 12. FOREST PLOT OF ODDS RATIOS
# # -----------------------------------------------------------------------------
# # Notes:
# #   (1) BMI and systolic BP are linear terms in the model (Section 9), so each
# #       has a single OR (vs indiv splines) and appears in the plot. If using
# #       spline specification, each has 3 basis coefficients that are difficult
# #       to interpret individually.
# #   (2) Continuous predictors are re-scaled to a per-1-SD odds ratio so effects
# #       are comparable. Step completed after model fitting (OR_per_SD = OR^SD); CI limits
# #       are rescaled the same way (valid because SD > 0).
# #   (3) sleep_quality is ordered Almost always < ... < Never, so
# #       OR > 1 = higher odds of a less sleepy category (better sleep).
# 
# # Survey-weighted SD of each continuous predictor in the plot
# 
# sd_vars <- c("drinks_per_day", "bmi", "mod_activity_min", "HEI2020", "sbp", "age", "poverty")
# wt_sd <- sapply(sd_vars, function(v) {
#   sqrt(as.numeric(svyvar(as.formula(paste0("~", v)), nhanes_design)))
# })
# cat("\nWeighted SDs used to rescale ORs (1 SD =):\n")
# print(round(wt_sd, 2))
# 
# # Plot labels that state the size of one SD, so the units are explicit
# term_labels <- c(
#   drinks_per_day   = sprintf("Alcohol (+%.1f drinks/day)",    wt_sd["drinks_per_day"]),
#   bmi              = sprintf("BMI (+%.1f kg/m²)",             wt_sd["bmi"]),
#   mod_activity_min = sprintf("Moderate activity (+%.0f min)", wt_sd["mod_activity_min"]),
#   HEI2020          = sprintf("Diet quality (+%.1f HEI pts)",  wt_sd["HEI2020"]),
#   sbp              = sprintf("Systolic BP (+%.0f mmHg)",      wt_sd["sbp"]),
#   age              = sprintf("Age (+%.1f yrs)",               wt_sd["age"]),
#   poverty          = sprintf("Income-poverty ratio (+%.1f)",  wt_sd["poverty"])
# )
# 
# or_plot <- or_table %>%
#   filter(term %in% sd_vars) %>%       # linear continuous terms (sex and race not shown)
#   mutate(
#     sd_unit = unname(wt_sd[term]),
#     OR      = OR^sd_unit,
#     CI_low  = CI_low^sd_unit,
#     CI_high = CI_high^sd_unit,
#     term    = unname(term_labels[term])
#   )
# 
# cat("\n--- Odds Ratios per 1 SD increase ---\n")
# print(or_plot %>% select(term, OR, CI_low, CI_high, p.value), n = Inf)
# 
# ggplot(or_plot, aes(x = OR, y = reorder(term, OR))) +
#   geom_point(size = 3, color = "#2C7BB6") +
#   geom_errorbar(aes(xmin = CI_low, xmax = CI_high),
#                 orientation = "y", width = 0.2, color = "#2C7BB6") +
#   geom_vline(xintercept = 1, linetype = "dashed", color = "gray50") +
#   scale_x_log10() +
#   labs(
#     title    = "Odds Ratios per 1 SD Increase in Predictor",
#     subtitle = "Survey-weighted ordinal logistic regression, NHANES 2017-2018",
#     x        = "Odds Ratio (95% CI, log scale)",
#     y        = NULL,
#     caption  = paste0("OR > 1 = higher odds of less daytime sleepiness (better sleep).\n",
#                       "Mutually adjusted, including sex and race/ethnicity (not shown).")
#   ) +
#   theme_minimal(base_size = 13) +
#   theme(plot.title = element_text(face = "bold"))
# 
# ggsave("nhanes_forest_plot.png", width = 8, height = 5.5, dpi = 150)
# cat("\nForest plot saved to nhanes_forest_plot.png\n")
# 
# # -----------------------------------------------------------------------------
# # 13. SPLINE VISUALIZATION (COMMENTED OUT; supporting analysis)
# #     Predicted probabilities with 95% bands for BMI and systolic BP
# # -----------------------------------------------------------------------------
# # Not part of the final model (BMI and SBP are linear in Section 9). Kept to show
# # the shape of the spline curves that the nonlinearity tests in Section 10b assessed.
# # This block refits its own model_spline (identical to the one in Section 9), so it
# # can be uncommented on its own (select, Ctrl+Shift+C). Needs df_design (Section 10).
# 
#  # Predicted probability of each daytime-sleepiness category across BMI and systolic BP, with 95% bands
# 
#  # Knot determination: extract knots from the original data. 
#  # ns(x, df = 3) places 2 interior knots at the 1/3 and 2/3 quantiles, 
#  # so using those same knots here makes this refit identical to model_spline in Section 9 
#  # (same joint and nonlinearity tests).
#  # Knots at the 25th/50th/75th percentiles would give a 4-term spline, i.e. a
#  # different model from the one tested in Section 10.
#  
# bmi_knots <- quantile(analytic$bmi, probs = c(1/3, 2/3), na.rm = TRUE)
#  bmi_bnd   <- range(analytic$bmi, na.rm = TRUE)
# 
#  sbp_knots <- quantile(analytic$sbp, probs = c(1/3, 2/3), na.rm = TRUE)
#  sbp_bnd   <- range(analytic$sbp, na.rm = TRUE)
# 
#  # Refit the model with explicit knots
#  model_spline <- svyolr(
#    sleep_quality ~
#      drinks_per_day +
#      ns(bmi, knots = bmi_knots, Boundary.knots = bmi_bnd) +
#      mod_activity_min +
#      HEI2020 +
#      ns(sbp, knots = sbp_knots, Boundary.knots = sbp_bnd) +
#      age + sex + race + poverty,
#    design = nhanes_design
#  )
# 
#  # -- Reference profile --------------------------------------------------------
#  # Every predictor other than the one on the x-axis is held at its median
#  # (continuous) or a reference category (sex = Male, race = Non-Hispanic White).
#  # Note: because non-drinkers and non-exercisers are coded 0, the medians of
#  # drinks_per_day and mod_activity_min may be 0 or very small.
#  
#  ref_profile <- data.frame(
#    drinks_per_day   = median(analytic$drinks_per_day, na.rm = TRUE),
#    bmi              = median(analytic$bmi, na.rm = TRUE),
#    mod_activity_min = median(analytic$mod_activity_min, na.rm = TRUE),
#    HEI2020          = median(analytic$HEI2020, na.rm = TRUE),
#    sbp              = median(analytic$sbp, na.rm = TRUE),
#    age              = median(analytic$age, na.rm = TRUE),
#    sex              = factor("Male", levels = levels(analytic$sex)),
#    race             = factor("Non-Hispanic White", levels = levels(analytic$race)),
#    poverty          = median(analytic$poverty, na.rm = TRUE)
#  )
# 
#  # Grids span the 1st-99th percentile of the observed data so the curves are not
#  # extrapolated into the sparse extremes
#  bmi_range <- ref_profile[rep(1, 100), ]
#  bmi_range$bmi <- seq(unname(quantile(analytic$bmi, 0.01)),
#                       unname(quantile(analytic$bmi, 0.99)), length.out = 100)
# 
#  sbp_range <- ref_profile[rep(1, 100), ]
#  sbp_range$sbp <- seq(unname(quantile(analytic$sbp, 0.01)),
#                       unname(quantile(analytic$sbp, 0.99)), length.out = 100)
# 
# 
#  # -- Predicted probabilities with 95% confidence bands -------------------------
#  # predict() gives point estimates only, so the bands are built by simulation:
#  #   1. Draw B sets of model parameters (slopes + cutpoints) from a multivariate
#  #      t distribution (design df) centered on the estimates, using the
#  #      design-based covariance matrix vcov(model_spline). This matches the t-based
#  #      inference used for the odds ratios.
#  #   2. Turn each draw into predicted category probabilities.
#  #   3. Take the 2.5th and 97.5th percentiles across draws at each x value.
#  # The band reflects sampling uncertainty in the estimated curve, not the
#  # person-to-person spread in sleepiness.
#  # Proportional odds model: P(Y <= k) = plogis(cutpoint_k - X %*% beta)
# 
#  b_all       <- coef(model_spline)                       # slopes and cutpoints ("|" in name)
#  V_all       <- vcov(model_spline)[names(b_all), names(b_all)]
#  thr_names   <- names(b_all)[grepl("\\|", names(b_all))]
#  slope_names <- setdiff(names(b_all), thr_names)
#  lev         <- levels(analytic$sleep_quality)    # ordered: most sleepy -> least sleepy
#  stopifnot(length(thr_names) == length(lev) - 1, !is.unsorted(b_all[thr_names]))
# 
#  # Right-hand side identical to the refit model above, so column names match coef()
#  rhs <- ~ drinks_per_day +
#    ns(bmi, knots = bmi_knots, Boundary.knots = bmi_bnd) +
#    mod_activity_min + HEI2020 +
#    ns(sbp, knots = sbp_knots, Boundary.knots = sbp_bnd) +
#    age + sex + race + poverty
# 
#  make_X <- function(newdata) {
#    X <- model.matrix(rhs, data = newdata)[, -1, drop = FALSE]
#    stopifnot(all(slope_names %in% colnames(X)))   # fail-safe if names don't line up
#    X[, slope_names, drop = FALSE]
#  }
# 
#  cat_probs <- function(X, beta, zeta) {
#    eta <- as.vector(X %*% beta)
#    cum <- plogis(outer(eta, zeta, function(e, z) z - e))        # P(Y <= k), n x (K-1)
#    K1  <- ncol(cum)
#    cbind(cum[, 1],
#          cum[, -1, drop = FALSE] - cum[, -K1, drop = FALSE],     # P(Y = k), middle levels
#          1 - cum[, K1])
#  }
# 
#  set.seed(2024)
#  B     <- 2000
#  mvn   <- MASS::mvrnorm(B, mu = rep(0, length(b_all)), Sigma = V_all)  # MASS:: only; not attached
#  w     <- sqrt(df_design / rchisq(B, df_design))                      # multivariate t scaling
#  draws <- sweep(mvn * w, 2, b_all, "+")
#  colnames(draws) <- names(b_all)
# 
#  pred_with_band <- function(newdata, xvar) {
#    X    <- make_X(newdata)
#    est  <- cat_probs(X, b_all[slope_names], b_all[thr_names])
#    sims <- simplify2array(lapply(seq_len(B), function(i)
#              cat_probs(X, draws[i, slope_names], draws[i, thr_names])))   # n x K x B
#    lo <- apply(sims, c(1, 2), quantile, probs = 0.025)
#    hi <- apply(sims, c(1, 2), quantile, probs = 0.975)
#    to_long <- function(m, nm) {
#      colnames(m) <- lev
#      as.data.frame(m) %>%
#        mutate(x = newdata[[xvar]]) %>%
#        pivot_longer(-x, names_to = "sleep_level", values_to = nm)
#    }
#    to_long(est, "prob") %>%
#      left_join(to_long(lo, "lo"), by = c("x", "sleep_level")) %>%
#      left_join(to_long(hi, "hi"), by = c("x", "sleep_level")) %>%
#      mutate(sleep_level = factor(sleep_level, levels = lev))
#  }
# 
#  # QC: the manual probabilities should match predict() on the same grid
#  chk <- tryCatch(
#    max(abs(cat_probs(make_X(bmi_range), b_all[slope_names], b_all[thr_names]) -
#            as.matrix(predict(model_spline, newdata = bmi_range, type = "probs")))),
#    error = function(e) NA_real_)
#  cat("\nCheck vs predict(): max abs difference =", signif(chk, 3),
#      "(should be ~0; NA means predict() was unavailable)\n")
# 
#  bmi_band <- pred_with_band(bmi_range, "bmi")
#  sbp_band <- pred_with_band(sbp_range, "sbp")
# 
#  plot_band <- function(d, xlab, ttl) {
#    ggplot(d, aes(x = x, y = prob)) +
#      geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#2C7BB6", alpha = 0.25) +
#      geom_line(color = "#2C7BB6", linewidth = 1) +
#      facet_wrap(~ sleep_level, scales = "free_y", ncol = 3,
#                 labeller = label_wrap_gen(width = 22)) +
#      labs(
#        title    = ttl,
#        subtitle = paste0("Line = predicted probability; band = 95% interval (design-based, t with ",
#                          df_design, " df).\nOther predictors at median / reference (male, Non-Hispanic White)."),
#        x        = xlab,
#        y        = "Predicted probability"
#      ) +
#      theme_minimal(base_size = 12) +
#      theme(plot.title = element_text(face = "bold"))
#  }
# 
#  # Interpretation guide: each panel is one answer to "how often do you feel overly sleepy
#  # during the day?". If a horizontal line can be drawn through the band across
#  # the whole x-range, the data are consistent with no relationship. Bands are
#  # widest at the extremes where data are sparse. Compare with the joint tests in
#  # Section 10 (BMI p = 0.043; systolic BP p = 0.303 in the last run).
# 
#  plot_band(bmi_band, "BMI (kg/m²)", "Predicted Daytime Sleepiness by BMI")
#  ggsave("nhanes_bmi_spline_plot.png", width = 10, height = 6, dpi = 150)
#  cat("BMI spline plot saved to nhanes_bmi_spline_plot.png\n")
# 
#  plot_band(sbp_band, "Systolic blood pressure (mmHg)", "Predicted Daytime Sleepiness by Systolic BP")
#  ggsave("nhanes_sbp_spline_plot.png", width = 10, height = 6, dpi = 150)
#  cat("SBP spline plot saved to nhanes_sbp_spline_plot.png\n")

# -----------------------------------------------------------------------------
# 14. TABLES FOR SUMMARY OUTPUTS (exported to Word and CSV)
# -----------------------------------------------------------------------------
# Builds the tables below from objects created in Sections 1-12 and writes
#   nhanes_sleep_tables.docx    one Word document containing every table
#   nhanes_tables/<id>.csv      one CSV file per table
#
#   T1   Sample flow: who was excluded at each step
#   T2   Weighted characteristics, overall and by daytime-sleepiness category
#   T3   Main results: crude and adjusted ORs (natural units and per 1 SD)
#   T4   Omnibus Wald test for each variable (race has 4 coefficients)
#   T5   Predicted probability of frequent sleepiness at selected values
#   T6   Multiple-testing adjustment for the five main predictors
#   T7a  Sensitivity analyses (ORs per 1 SD under alternative choices)
#   T7b  Functional form of BMI and systolic BP (linear vs. spline)
#   T8   Proportional-odds check: cutpoint-specific ORs
#   T9a  Missing data by variable
#   T9b  Included vs. excluded adults
#   T10  Interaction tests (exploratory)
#
# Each table is built inside tryCatch, so a problem in one table is reported and the
# others still run. Run Sections 1-12 first (Section 13 is not needed).
# Direction of every OR: OR > 1 = higher odds of LESS daytime sleepiness.

for (pk in c("flextable", "officer")) {
  if (!requireNamespace(pk, quietly = TRUE)) install.packages(pk)
}
out_dir <- "nhanes_tables"
dir.create(out_dir, showWarnings = FALSE)

# -- Helpers --------------------------------------------------------------------
fmt_p  <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
fmt_n  <- function(x) format(round(x), big.mark = ",", trim = TRUE)
fmt_or <- function(or, lo, hi, d = 2) {
  ifelse(is.na(or), "",
         sprintf(paste0("%.", d, "f (%.", d, "f-%.", d, "f)"), or, lo, hi))
}

# OR, 95% CI (t distribution, design df) and p-value for every slope in a fitted model.
# Works for svyolr (cutpoints, names containing "|", are dropped) and svyglm fits.
ors_from_fit <- function(fit, ddf) {
  b    <- coef(fit)
  s_e  <- sqrt(diag(vcov(fit)))[names(b)]
  keep <- !grepl("\\|", names(b)) & names(b) != "(Intercept)"
  tc   <- qt(0.975, ddf)
  out  <- tibble::tibble(term = names(b)[keep], est = unname(b[keep]), se = unname(s_e[keep]))
  out$OR <- exp(out$est)
  out$lo <- exp(out$est - tc * out$se)
  out$hi <- exp(out$est + tc * out$se)
  out$p  <- 2 * pt(abs(out$est / out$se), ddf, lower.tail = FALSE)
  out
}

# Design-based Wald test of H0: L %*% beta = 0 for the coefficients in idx, reported as an
# F statistic with the design df (Korn-Graubard adjustment; q and design df - q + 1 df).
# With L = NULL it tests that all coefficients in idx are zero.
wald_F <- function(b, V, idx, ddf, L = NULL) {
  bt <- b[idx]
  Vt <- V[idx, idx, drop = FALSE]
  if (is.null(L)) L <- diag(length(idx))
  Lb <- L %*% bt
  W  <- as.numeric(t(Lb) %*% solve(L %*% Vt %*% t(L), Lb))
  q  <- nrow(L)
  Fs <- W * (ddf - q + 1) / (ddf * q)
  list(F = Fs, df1 = q, df2 = ddf - q + 1,
       p = pf(Fs, q, ddf - q + 1, lower.tail = FALSE))
}

# Contrasts that are zero exactly when a natural spline (df = 3) is a straight line
lin_contrasts <- function(x, df = 3) {
  B   <- matrix(as.numeric(splines::ns(x, df = df)), nrow = length(x))
  fit <- lm(x ~ B)
  stopifnot(max(abs(resid(fit))) < 1e-6)
  gam <- unname(coef(fit)[-1])
  t(qr.Q(qr(matrix(gam, ncol = 1)), complete = TRUE)[, -1, drop = FALSE])
}

# OR per 1 SD (95% CI) for one term of an ORs table (needs est and se columns)
sd_cell <- function(tab, term, s, ddf, invert = FALSE, normal = FALSE) {
  r <- tab[tab$term == term, ]
  if (nrow(r) == 0) return("")
  e  <- if (invert) -r$est else r$est
  cr <- if (normal) qnorm(0.975) else qt(0.975, ddf)
  fmt_or(exp(e * s), exp((e - cr * r$se) * s), exp((e + cr * r$se) * s))
}

n_des <- function(d) sum(weights(d) > 0)     # unweighted n, also valid for subset designs

# Registry of finished tables; a failed table is reported and skipped
tbls <- list()
add_table <- function(id, title, expr, note = NULL) {
  res <- tryCatch(expr, error = function(e) {
    message("  Table ", id, " FAILED: ", conditionMessage(e))
    NULL
  })
  if (!is.null(res)) {
    tbls[[id]] <<- list(title = title,
                        data  = as.data.frame(res, stringsAsFactors = FALSE, check.names = FALSE),
                        note  = note)
    message("  Table ", id, " built (", nrow(res), " rows)")
  }
  invisible(NULL)
}

# -- Shared definitions ---------------------------------------------------------
rhs_txt <- "drinks_per_day + bmi + mod_activity_min + HEI2020 + sbp + age + sex + race + poverty"
f_adj   <- as.formula(paste("sleep_quality ~", rhs_txt))
lev     <- levels(analytic$sleep_quality)               # ordered: most sleepy -> least sleepy
short   <- sub("\\s*-\\s.*$", "", lev)                  # "Almost always", "Often", ...
main5   <- c("drinks_per_day", "bmi", "mod_activity_min", "HEI2020", "sbp")
tc      <- qt(0.975, df_design)

cont_spec <- data.frame(
  var    = c("drinks_per_day", "bmi", "mod_activity_min", "HEI2020", "sbp", "age", "poverty"),
  label  = c("Alcohol (drinks per drinking day)", "BMI", "Moderate recreational activity",
             "Diet quality (HEI-2020)", "Systolic blood pressure", "Age", "Income-poverty ratio"),
  unit   = c("per 1 drink", "per 1 kg/m2", "per 1 min/day", "per 1 point", "per 1 mmHg",
             "per 1 year", "per 1 unit"),
  d_unit = c(2, 3, 3, 3, 3, 3, 2),      # decimals for per-unit ORs
  d_desc = c(1, 1, 0, 1, 0, 1, 2),      # decimals for SDs
  stringsAsFactors = FALSE
)

adj <- ors_from_fit(model, df_design)   # adjusted ORs from the main model

# Data for the sensitivity and proportional-odds tables: outcome indicators added
analytic2 <- analytic
analytic2$freq_sleepy <- as.integer(analytic2$sleep_quality %in% lev[1:2])
for (i in 1:4) analytic2[[paste0("bin", i)]] <- as.integer(as.integer(analytic2$sleep_quality) > i)
des_a <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTDRD1,
                   data = analytic2, nest = TRUE)

# Participant flow data (used by T1 and T9)
flow_base <- demog_clean %>%
  left_join(sleep_clean,    by = "SEQN") %>%
  left_join(alcohol_clean,  by = "SEQN") %>%
  left_join(bodymsmt_clean, by = "SEQN") %>%
  left_join(physactv_clean, by = "SEQN") %>%
  left_join(bp_clean,       by = "SEQN") %>%
  left_join(hei_data,       by = "SEQN")
cc_vars <- c("drinks_per_day", "bmi", "mod_activity_min", "HEI2020", "sbp",
             "age", "sex", "race", "poverty")
s_adult <- flow_base %>% filter(age >= 18)
s_sleep <- s_adult %>% filter(!is.na(sleep_quality))
s_diet  <- s_sleep %>% filter(!is.na(WTDRD1), WTDRD1 > 0)
s_hei   <- s_diet  %>% filter(!is.na(HEI2020))
s_race  <- s_hei   %>% filter(!is.na(race))
s_cc    <- s_race  %>% filter(if_all(all_of(cc_vars), ~ !is.na(.x)))
if (nrow(s_cc) != nrow(analytic)) {
  warning("Rebuilt analytic sample (", nrow(s_cc), ") differs from `analytic` (",
          nrow(analytic), "); check the Section 6 filters.")
}

message("\nBuilding tables...")

# =============================================================================
# T1. Sample flow
# =============================================================================
add_table("T1", "Table 1. Participant flow: construction of the analytic sample", {
  steps_n <- c(nrow(demog_clean), nrow(s_adult), nrow(s_sleep), nrow(s_diet),
               nrow(s_hei), nrow(s_race), nrow(s_cc))
  steps_w <- c(NA, NA, NA, sum(s_diet$WTDRD1), sum(s_hei$WTDRD1),
               sum(s_race$WTDRD1), sum(s_cc$WTDRD1))
  data.frame(
    Step = c("All NHANES 2017-2018 participants",
             "Adults (age 18 or older)",
             "Answered the daytime sleepiness question (SLQ120)",
             "Valid Day 1 dietary recall (WTDRD1 > 0)",
             "Valid HEI-2020 diet quality score",
             "Known race/ethnicity",
             "Complete data on all model variables (analytic sample)"),
    `Unweighted n`            = fmt_n(steps_n),
    `Excluded at this step`   = c("", fmt_n(-diff(steps_n))),
    `% of adults retained`    = c("", "100.0", sprintf("%.1f", 100 * steps_n[3:7] / steps_n[2])),
    `Weighted N, millions`    = ifelse(is.na(steps_w), "", sprintf("%.1f", steps_w / 1e6)),
    check.names = FALSE, stringsAsFactors = FALSE
  )
}, note = paste0("Weighted N uses the Day 1 dietary weight (WTDRD1), which is defined only for ",
                 "participants with a valid recall. 'Known race/ethnicity' drops anyone whose race/ethnicity ",
                 "is missing in the analysis file, including any category that was not recoded in Section 5. ",
                 "Remaining exclusions are missing alcohol, BMI, activity, blood pressure, or income-poverty ratio."))

# =============================================================================
# T2. Weighted characteristics, overall and by sleepiness category
# =============================================================================
add_table("T2", "Table 2. Weighted characteristics of U.S. adults by frequency of daytime sleepiness", {
  groups <- c(list(Overall = nhanes_design),
              setNames(lapply(lev, function(l) subset(nhanes_design, sleep_quality == l)), lev))
  n_unw <- c(nrow(analytic), as.integer(table(analytic$sleep_quality)[lev]))
  n_w   <- c(sum(weights(nhanes_design)),
             as.numeric(tapply(weights(nhanes_design), analytic$sleep_quality, sum)[lev]))
  
  cell_cont <- function(d, v, dig) {
    m <- svymean(as.formula(paste0("~", v)), d, na.rm = TRUE)
    sprintf(paste0("%.", dig, "f (%.", dig, "f)"), as.numeric(coef(m))[1], as.numeric(SE(m))[1])
  }
  cell_cat <- function(d, v, lv) {
    m <- svymean(as.formula(paste0("~", v)), d, na.rm = TRUE)
    i <- which(names(coef(m)) == paste0(v, lv))
    sprintf("%.1f (%.1f)", 100 * as.numeric(coef(m))[i], 100 * as.numeric(SE(m))[i])
  }
  p_cont <- function(v) {
    fit <- svyglm(as.formula(paste0(v, " ~ sleep_quality")), nhanes_design)
    fmt_p(regTermTest(fit, ~sleep_quality)$p)
  }
  p_cat <- function(v) {
    fmt_p(svychisq(as.formula(paste0("~", v, " + sleep_quality")), nhanes_design)$p.value)
  }
  across_groups <- function(f) vapply(groups, f, character(1), USE.NAMES = FALSE)
  
  m_out <- svymean(~sleep_quality, nhanes_design)
  pct   <- sprintf("%.1f (%.1f)", 100 * as.numeric(coef(m_out)), 100 * as.numeric(SE(m_out)))
  
  rows <- list(
    c("Unweighted n", fmt_n(n_unw), ""),
    c("Weighted N, millions", sprintf("%.1f", n_w / 1e6), ""),
    c("Share of adults, weighted % (SE)", "100", pct, "")
  )
  cont_desc <- list(
    list("age", "Age, years, mean (SE)", 1),
    list("bmi", "BMI, kg/m2, mean (SE)", 1),
    list("sbp", "Systolic BP, mmHg, mean (SE)", 1),
    list("drinks_per_day", "Alcohol, drinks per drinking day (0 = non-drinker), mean (SE)", 1),
    list("mod_activity_min", "Moderate recreational activity, min/day (0 = none), mean (SE)", 0),
    list("HEI2020", "Diet quality, HEI-2020 score, mean (SE)", 1),
    list("poverty", "Income-poverty ratio, mean (SE)", 2)
  )
  for (s in cont_desc) {
    rows[[length(rows) + 1]] <- c(s[[2]],
                                  across_groups(function(d) cell_cont(d, s[[1]], s[[3]])), p_cont(s[[1]]))
  }
  rows[[length(rows) + 1]] <- c("Female, % (SE)",
                                across_groups(function(d) cell_cat(d, "sex", "Female")), p_cat("sex"))
  rows[[length(rows) + 1]] <- c("Race/ethnicity, % (SE)", rep("", 6), p_cat("race"))
  for (lv in levels(analytic$race)) {
    rows[[length(rows) + 1]] <- c(paste0("    ", lv),
                                  across_groups(function(d) cell_cat(d, "race", lv)), "")
  }
  out <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  names(out) <- c("Characteristic", "Overall", short, "p-value")
  out
}, note = paste0("Columns are how often adults feel overly sleepy during the day: ", paste(lev, collapse = "; "),
                 ". Values are survey-weighted (WTDRD1). p-values compare the five categories ",
                 "(design-based F test for continuous variables; Rao-Scott F test for categorical variables)."))

# =============================================================================
# T3. Main results: crude and adjusted ORs
# =============================================================================
add_table("T3", "Table 3. Association of each predictor with daytime sleepiness: crude and adjusted odds ratios", {
  crude <- dplyr::bind_rows(lapply(c(cont_spec$var, "sex", "race"), function(v) {
    fit <- svyolr(as.formula(paste("sleep_quality ~", v)), design = nhanes_design)
    ors_from_fit(fit, df_design)
  }))
  cols <- c("Predictor", "Comparison", "1 SD", "Crude OR (95% CI)", "Crude p",
            "Adjusted OR (95% CI)", "Adjusted p", "Adjusted OR per 1 SD (95% CI)")
  mk <- function(...) {
    r <- data.frame(..., check.names = FALSE, stringsAsFactors = FALSE)
    names(r) <- cols
    r
  }
  cont_rows <- lapply(seq_len(nrow(cont_spec)), function(i) {
    v  <- cont_spec$var[i]
    a  <- adj[adj$term == v, ]
    cr <- crude[crude$term == v, ]
    s  <- wt_sd[[v]]
    mk(cont_spec$label[i], cont_spec$unit[i], formatC(s, format = "f", digits = cont_spec$d_desc[i]),
       fmt_or(cr$OR, cr$lo, cr$hi, cont_spec$d_unit[i]), fmt_p(cr$p),
       fmt_or(a$OR, a$lo, a$hi, cont_spec$d_unit[i]), fmt_p(a$p),
       sd_cell(adj, v, s, df_design))
  })
  ref_row <- function(pred, comp) {
    mk(pred, comp, "", "1.00 (reference)", "", "1.00 (reference)", "", "")
  }
  cat_row <- function(pred, comp, term) {
    a  <- adj[adj$term == term, ]
    cr <- crude[crude$term == term, ]
    mk(pred, comp, "", fmt_or(cr$OR, cr$lo, cr$hi), fmt_p(cr$p),
       fmt_or(a$OR, a$lo, a$hi), fmt_p(a$p), "")
  }
  race_lv   <- levels(analytic$race)
  race_rows <- lapply(race_lv[-1], function(lv) {
    cat_row("", paste0(lv, " vs. ", race_lv[1]), paste0("race", lv))
  })
  do.call(rbind, c(cont_rows,
                   list(ref_row("Sex", "Male (reference)"), cat_row("", "Female vs. male", "sexFemale"),
                        ref_row("Race/ethnicity", paste0(race_lv[1], " (reference)"))),
                   race_rows))
}, note = paste0("Survey-weighted proportional-odds (ordinal logistic) models; the outcome is how often adults feel ",
                 "overly sleepy, ordered from 'almost always' to 'never', so OR > 1 means higher odds of less sleepiness. ",
                 "Crude = one predictor at a time. Adjusted = all predictors shown, entered together. ",
                 "'Per 1 SD' = weighted SD of the predictor in the analytic sample. 95% CIs and p-values use the t ",
                 "distribution with ", df_design, " design degrees of freedom."))

# =============================================================================
# T4. Omnibus tests
# =============================================================================
add_table("T4", "Table 4. Omnibus (joint) test for each variable in the adjusted model", {
  b_m <- coef(model)
  V_m <- vcov(model)
  omni_vars <- c(cont_spec$var, "sex", "race")
  omni_lab  <- c(cont_spec$label, "Sex", "Race/ethnicity")
  do.call(rbind, lapply(seq_along(omni_vars), function(i) {
    v   <- omni_vars[i]
    idx <- if (v %in% c("sex", "race")) names(b_m)[startsWith(names(b_m), v)] else v
    w   <- wald_F(b_m, V_m, idx, df_design)
    data.frame(Variable = omni_lab[i],
               `Coefficients tested` = length(idx),
               `F statistic` = sprintf("%.2f", w$F),
               `df (numerator, denominator)` = sprintf("%d, %.0f", as.integer(w$df1), w$df2),
               `p-value` = fmt_p(w$p),
               check.names = FALSE, stringsAsFactors = FALSE)
  }))
}, note = paste0("Design-based Wald F test that all coefficients for the variable are zero, adjusting for all other ",
                 "predictors. For race/ethnicity this is the test that matters; the individual category p-values in ",
                 "Table 3 compare each group only with the reference group."))

# =============================================================================
# T5. Predicted probabilities
# =============================================================================
add_table("T5", "Table 5. Predicted probability of frequent daytime sleepiness at selected predictor values", {
  b_all       <- coef(model)
  V_all       <- vcov(model)[names(b_all), names(b_all)]
  thr_names   <- names(b_all)[grepl("\\|", names(b_all))]
  slope_names <- setdiff(names(b_all), thr_names)
  rhs_lin     <- as.formula(paste("~", rhs_txt))
  
  # Parameter draws from a multivariate t (design df) with the design-based covariance
  set.seed(2024)
  B     <- 2000
  mvn   <- MASS::mvrnorm(B, mu = rep(0, length(b_all)), Sigma = V_all)
  w     <- sqrt(df_design / rchisq(B, df_design))
  draws <- sweep(mvn * w, 2, b_all, "+")
  colnames(draws) <- names(b_all)
  
  ref14 <- data.frame(
    drinks_per_day   = median(analytic$drinks_per_day),
    bmi              = median(analytic$bmi),
    mod_activity_min = median(analytic$mod_activity_min),
    HEI2020          = median(analytic$HEI2020),
    sbp              = median(analytic$sbp),
    age              = median(analytic$age),
    sex              = factor("Male", levels = levels(analytic$sex)),
    race             = factor("Non-Hispanic White", levels = levels(analytic$race)),
    poverty          = median(analytic$poverty)
  )
  
  # P(Often or Almost always) = P(Y <= 2) = plogis(cutpoint_2 - X beta)
  pred_row <- function(var, value) {
    nd <- ref14
    nd[[var]] <- if (var == "sex") factor(value, levels = levels(analytic$sex)) else value
    X <- model.matrix(rhs_lin, nd)[, slope_names, drop = FALSE]
    est <- plogis(b_all[[thr_names[2]]] - as.numeric(X %*% b_all[slope_names]))
    sim <- plogis(draws[, thr_names[2]] - as.numeric(X %*% t(draws[, slope_names, drop = FALSE])))
    ci  <- quantile(sim, c(0.025, 0.975))
    sprintf("%.1f%% (%.1f-%.1f)", 100 * est, 100 * ci[1], 100 * ci[2])
  }
  
  q_hei <- unname(quantile(analytic$HEI2020, c(0.25, 0.75)))
  scen <- list(
    list("BMI (kg/m2)", "bmi", c(22, 27, 32, 37), c("22", "27", "32", "37")),
    list("Diet quality (HEI-2020 score)", "HEI2020", q_hei,
         sprintf("%.0f (%s percentile)", q_hei, c("25th", "75th"))),
    list("Alcohol (drinks per drinking day)", "drinks_per_day", c(0, 2, 4),
         c("0 (non-drinker)", "2", "4")),
    list("Systolic BP (mmHg)", "sbp", c(110, 120, 130, 140), c("110", "120", "130", "140")),
    list("Moderate recreational activity (min/day)", "mod_activity_min", c(0, 30, 60),
         c("0 (none)", "30", "60")),
    list("Age (years)", "age", c(30, 50, 70), c("30", "50", "70")),
    list("Sex", "sex", c("Male", "Female"), c("Male", "Female"))
  )
  rows <- list()
  for (s in scen) {
    for (j in seq_along(s[[3]])) {
      rows[[length(rows) + 1]] <- data.frame(
        Predictor = if (j == 1) s[[1]] else "", Value = s[[4]][j],
        `Predicted % often or almost always sleepy (95% CI)` = pred_row(s[[2]], s[[3]][j]),
        check.names = FALSE, stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, rows)
}, note = paste0("'Frequent sleepiness' = feeling overly sleepy during the day 5 or more times per month (often or almost ",
                 "always). Predictions come from the adjusted model with all other predictors held at the sample median ",
                 "(continuous; the median alcohol and activity values may be 0) or reference category (male, Non-Hispanic White). ",
                 "Intervals are the 2.5th-97.5th percentiles of 2,000 draws from the model's design-based sampling distribution. ",
                 "HEI-2020 percentiles are unweighted."))

# =============================================================================
# T6. Multiple-testing adjustment
# =============================================================================
add_table("T6", "Table 6. Multiple-testing adjustment for the five main predictors", {
  p_raw <- vapply(main5, function(v) adj$p[adj$term == v], numeric(1))
  out <- data.frame(
    Predictor = cont_spec$label[match(main5, cont_spec$var)],
    `Adjusted OR per 1 SD (95% CI)` = vapply(main5, function(v) sd_cell(adj, v, wt_sd[[v]], df_design), character(1)),
    `Raw p` = fmt_p(p_raw),
    `Holm-adjusted p` = fmt_p(p.adjust(p_raw, "holm")),
    `FDR-adjusted p (Benjamini-Hochberg)` = fmt_p(p.adjust(p_raw, "BH")),
    check.names = FALSE, stringsAsFactors = FALSE)
  rownames(out) <- NULL
  out
}, note = paste0("Adjustment is across the five predictors that address the research question (alcohol, BMI, activity, ",
                 "diet quality, blood pressure); age, sex, race/ethnicity and income are treated as covariates. ",
                 "Holm controls the familywise error rate; Benjamini-Hochberg controls the false discovery rate."))

# =============================================================================
# T7a. Sensitivity analyses
# =============================================================================
add_table("T7a", "Table 7a. Sensitivity of the adjusted odds ratios (per 1 SD) to analytic choices", {
  num <- function(x) suppressWarnings(as.numeric(as.character(x)))
  mvpa_df <- physactv %>%
    transmute(
      SEQN     = as.integer(SEQN),
      mod_days = ifelse(num(PAQ670) %in% c(77, 99), NA, num(PAQ670)),
      mod_min  = ifelse(num(PAD675) %in% c(7777, 9999), NA, num(PAD675)),
      vig_days = ifelse(num(PAQ655) %in% c(77, 99), NA, num(PAQ655)),
      vig_min  = ifelse(num(PAD660) %in% c(7777, 9999), NA, num(PAD660)),
      mod_wk   = ifelse(as.character(PAQ665) %in% c("No", "2"), 0, mod_days * mod_min),
      vig_wk   = ifelse(as.character(PAQ650) %in% c("No", "2"), 0, vig_days * vig_min),
      mvpa_week_min = mod_wk + 2 * vig_wk
    ) %>%
    select(SEQN, mvpa_week_min)
  analytic3 <- analytic2 %>% left_join(mvpa_df, by = "SEQN")
  des_b <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTDRD1,
                     data = analytic3, nest = TRUE)
  
  # 1 binary outcome (frequent sleepiness vs. not); ORs inverted so OR > 1 = less sleepy
  fit_bin <- svyglm(as.formula(paste("freq_sleepy ~", rhs_txt)), design = des_b,
                    family = quasibinomial())
  # 2 MEC exam weight
  ok_mec  <- !is.na(analytic2$WTMEC2YR) & analytic2$WTMEC2YR > 0
  des_mec <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTMEC2YR,
                       data = analytic2[ok_mec, ], nest = TRUE)
  fit_mec <- svyolr(f_adj, design = des_mec)
  # 3 drinkers only
  des_dr  <- subset(des_b, drinks_per_day > 0)
  fit_dr  <- svyolr(f_adj, design = des_dr)
  # 4 alternative activity measure: weekly moderate-equivalent recreational minutes
  des_alt <- subset(des_b, !is.na(mvpa_week_min))
  f_alt   <- as.formula(paste("sleep_quality ~", sub("mod_activity_min", "mvpa_week_min", rhs_txt)))
  fit_alt <- svyolr(f_alt, design = des_alt)
  sd_alt  <- sqrt(as.numeric(svyvar(~mvpa_week_min, des_alt)))
  
  tab_bin <- ors_from_fit(fit_bin, degf(des_b))
  tab_mec <- ors_from_fit(fit_mec, degf(des_mec))
  tab_dr  <- ors_from_fit(fit_dr,  degf(des_dr))
  tab_alt <- ors_from_fit(fit_alt, degf(des_alt))
  
  out <- do.call(rbind, lapply(main5, function(v) {
    s <- wt_sd[[v]]
    alt_term <- if (v == "mod_activity_min") "mvpa_week_min" else v
    alt_sd   <- if (v == "mod_activity_min") sd_alt else s
    data.frame(
      Predictor = cont_spec$label[cont_spec$var == v],
      `Primary model`               = sd_cell(adj, v, s, df_design),
      `Binary outcome`              = sd_cell(tab_bin, v, s, degf(des_b), invert = TRUE),
      `MEC exam weight`             = sd_cell(tab_mec, v, s, degf(des_mec)),
      `Drinkers only`               = sd_cell(tab_dr,  v, s, degf(des_dr)),
      `Alternative activity measure` = sd_cell(tab_alt, alt_term, alt_sd, degf(des_alt)),
      `Normal-based CIs`            = sd_cell(adj, v, s, df_design, normal = TRUE),
      check.names = FALSE, stringsAsFactors = FALSE)
  }))
  rbind(out,
        data.frame(Predictor = "Unweighted n",
                   `Primary model` = fmt_n(n_des(des_a)), `Binary outcome` = fmt_n(n_des(des_b)),
                   `MEC exam weight` = fmt_n(n_des(des_mec)), `Drinkers only` = fmt_n(n_des(des_dr)),
                   `Alternative activity measure` = fmt_n(n_des(des_alt)),
                   `Normal-based CIs` = fmt_n(n_des(des_a)),
                   check.names = FALSE, stringsAsFactors = FALSE),
        data.frame(Predictor = "Design df",
                   `Primary model` = as.character(degf(des_a)), `Binary outcome` = as.character(degf(des_b)),
                   `MEC exam weight` = as.character(degf(des_mec)), `Drinkers only` = as.character(degf(des_dr)),
                   `Alternative activity measure` = as.character(degf(des_alt)),
                   `Normal-based CIs` = as.character(degf(des_a)),
                   check.names = FALSE, stringsAsFactors = FALSE))
}, note = paste0("Cells are adjusted OR per 1 SD (95% CI); OR > 1 = less daytime sleepiness. Binary outcome: logistic model for ",
                 "frequent sleepiness (often or almost always vs. less often), with ORs inverted so the direction matches ",
                 "the ordinal model. MEC exam weight: WTMEC2YR instead of the Day 1 dietary weight. Drinkers only: adults ",
                 "reporting at least one drink per drinking day (the SD used for scaling is the full-sample SD). ",
                 "Alternative activity measure: weekly minutes of moderate plus 2 x vigorous recreational activity, ",
                 "scaled by its own SD. Normal-based CIs use 1.96 instead of the t critical value."))

# =============================================================================
# T7b. Functional form of BMI and systolic BP
# =============================================================================
add_table("T7b", "Table 7b. Functional form of BMI and systolic blood pressure: linear term vs. natural spline", {
  model_spl <- svyolr(
    sleep_quality ~ drinks_per_day + ns(bmi, df = 3) + mod_activity_min + HEI2020 +
      ns(sbp, df = 3) + age + sex + race + poverty,
    design = nhanes_design)
  bs <- coef(model_spl)
  Vs <- vcov(model_spl)
  do.call(rbind, lapply(c("bmi", "sbp"), function(v) {
    idx   <- names(bs)[grepl(paste0("ns(", v, ","), names(bs), fixed = TRUE)]
    joint <- wald_F(bs, Vs, idx, df_design)
    nonl  <- wald_F(bs, Vs, idx, df_design, L = lin_contrasts(analytic[[v]], df = length(idx)))
    a     <- adj[adj$term == v, ]
    data.frame(
      Variable = cont_spec$label[cont_spec$var == v],
      `Linear term: OR per 1 SD (95% CI)` = sd_cell(adj, v, wt_sd[[v]], df_design),
      `Linear term p` = fmt_p(a$p),
      `Spline: joint test of association` = sprintf("F(%d, %.0f) = %.2f, p = %s", as.integer(joint$df1), joint$df2, joint$F, fmt_p(joint$p)),
      `Spline: test of nonlinearity` = sprintf("F(%d, %.0f) = %.2f, p = %s", as.integer(nonl$df1), nonl$df2, nonl$F, fmt_p(nonl$p)),
      check.names = FALSE, stringsAsFactors = FALSE)
  }))
}, note = paste0("Spline = natural cubic spline with 3 degrees of freedom. The joint test asks whether the variable is associated ",
                 "with sleepiness in any form; the nonlinearity test asks whether the association departs from a straight line. ",
                 "A nonlinearity p-value above 0.05 does not prove linearity (the test has limited power). Both variables are ",
                 "modeled as linear terms in the main analysis."))

# =============================================================================
# T8. Proportional-odds check
# =============================================================================
add_table("T8", "Table 8. Proportional-odds check: adjusted odds ratios at each cutpoint of the outcome", {
  cut_tabs <- lapply(1:4, function(i) {
    fit <- svyglm(as.formula(paste0("bin", i, " ~ ", rhs_txt)), design = des_a,
                  family = quasibinomial())
    ors_from_fit(fit, degf(des_a))
  })
  race_lv <- levels(analytic$race)
  rows <- list()
  add_row <- function(label, term, s) {
    cells <- vapply(cut_tabs, function(tb) sd_cell(tb, term, s, degf(des_a)), character(1))
    rows[[length(rows) + 1]] <<- c(label, sd_cell(adj, term, s, df_design), cells)
  }
  for (i in seq_len(nrow(cont_spec))) {
    add_row(paste0(cont_spec$label[i], " (per 1 SD)"), cont_spec$var[i], wt_sd[[cont_spec$var[i]]])
  }
  add_row("Female vs. male", "sexFemale", 1)
  for (lv in race_lv[-1]) add_row(paste0(lv, " vs. ", race_lv[1]), paste0("race", lv), 1)
  out <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  names(out) <- c("Predictor", "Ordinal model (common OR)", paste0("Above '", short[1:4], "'"))
  out
}, note = paste0("Each cutpoint column compares adults in categories above that level with adults at or below it (for ",
                 "example, 'Above Often' = sometimes, rarely or never sleepy vs. often or almost always sleepy), using a ",
                 "survey-weighted logistic model with all predictors. OR > 1 = less daytime sleepiness. Under the ",
                 "proportional-odds assumption these should be similar to each other and to the common OR; this is an ",
                 "informal check, and the cutpoint-specific estimates are imprecise."))

# =============================================================================
# T9a. Missing data by variable
# =============================================================================
add_table("T9a", "Table 9a. Missing data among adults with a sleepiness answer and a valid Day 1 dietary recall", {
  mv <- c(drinks_per_day = "Alcohol (drinks per drinking day)", bmi = "BMI",
          mod_activity_min = "Moderate recreational activity", HEI2020 = "HEI-2020 diet quality score",
          sbp = "Systolic blood pressure", poverty = "Income-poverty ratio",
          race = "Race/ethnicity (missing or not coded)")
  n0  <- nrow(s_diet)
  out <- data.frame(
    Variable = unname(mv),
    `Missing, n` = fmt_n(vapply(names(mv), function(v) sum(is.na(s_diet[[v]])), numeric(1))),
    `Missing, %` = sprintf("%.1f", vapply(names(mv), function(v) 100 * mean(is.na(s_diet[[v]])), numeric(1))),
    check.names = FALSE, stringsAsFactors = FALSE)
  rbind(out, data.frame(
    Variable = "Any variable missing (excluded from the analytic sample)",
    `Missing, n` = fmt_n(n0 - nrow(s_cc)),
    `Missing, %` = sprintf("%.1f", 100 * (n0 - nrow(s_cc)) / n0),
    check.names = FALSE, stringsAsFactors = FALSE))
}, note = paste0("Denominator: ", fmt_n(nrow(s_diet)), " adults who answered the sleepiness question and have a valid Day 1 ",
                 "dietary recall. A person can be missing more than one variable, so the rows do not sum to the last row. ",
                 "Age and sex are never missing."))

# =============================================================================
# T9b. Included vs. excluded adults
# =============================================================================
add_table("T9b", "Table 9b. Adults included in vs. excluded from the analytic sample (weighted)", {
  pre <- s_diet %>% mutate(included = SEQN %in% analytic$SEQN)
  des_pre <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTDRD1, data = pre, nest = TRUE)
  d_in  <- subset(des_pre, included)
  d_out <- subset(des_pre, !included)
  
  mean_of <- function(d, v) {
    m <- svymean(as.formula(paste0("~", v)), d, na.rm = TRUE)
    c(est = as.numeric(coef(m))[1], se = as.numeric(SE(m))[1])
  }
  var_of  <- function(d, v) as.numeric(svyvar(as.formula(paste0("~", v)), d, na.rm = TRUE))
  prop_of <- function(d, v, lv) {
    m <- svymean(as.formula(paste0("~", v)), d, na.rm = TRUE)
    as.numeric(coef(m))[which(names(coef(m)) == paste0(v, lv))]
  }
  se_of <- function(d, v, lv) {
    m <- svymean(as.formula(paste0("~", v)), d, na.rm = TRUE)
    as.numeric(SE(m))[which(names(coef(m)) == paste0(v, lv))]
  }
  smd_c <- function(v) {
    (mean_of(d_in, v)[["est"]] - mean_of(d_out, v)[["est"]]) /
      sqrt((var_of(d_in, v) + var_of(d_out, v)) / 2)
  }
  smd_p <- function(p1, p0) (p1 - p0) / sqrt((p1 * (1 - p1) + p0 * (1 - p0)) / 2)
  
  rows <- list()
  cont_row <- function(label, v, dig) {
    mi <- mean_of(d_in, v); mo <- mean_of(d_out, v)
    rows[[length(rows) + 1]] <<- c(label,
                                   sprintf(paste0("%.", dig, "f (%.", dig, "f)"), mi[["est"]], mi[["se"]]),
                                   sprintf(paste0("%.", dig, "f (%.", dig, "f)"), mo[["est"]], mo[["se"]]),
                                   sprintf("%.2f", smd_c(v)))
  }
  prop_row <- function(label, v, lv) {
    p1 <- prop_of(d_in, v, lv); p0 <- prop_of(d_out, v, lv)
    rows[[length(rows) + 1]] <<- c(label,
                                   sprintf("%.1f (%.1f)", 100 * p1, 100 * se_of(d_in, v, lv)),
                                   sprintf("%.1f (%.1f)", 100 * p0, 100 * se_of(d_out, v, lv)),
                                   sprintf("%.2f", smd_p(p1, p0)))
  }
  hdr <- function(label) rows[[length(rows) + 1]] <<- c(label, "", "", "")
  
  cont_row("Age, years, mean (SE)", "age", 1)
  prop_row("Female, % (SE)", "sex", "Female")
  cont_row("Income-poverty ratio, mean (SE) [among those with a value]", "poverty", 2)
  hdr("Race/ethnicity, % (SE) [among those with a value]")
  for (lv in levels(analytic$race)) prop_row(paste0("    ", lv), "race", lv)
  hdr("Daytime sleepiness, % (SE)")
  for (i in seq_along(lev)) prop_row(paste0("    ", short[i]), "sleep_quality", lev[i])
  
  out <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  names(out) <- c("Characteristic",
                  paste0("Included (n = ", fmt_n(sum(pre$included)), ")"),
                  paste0("Excluded (n = ", fmt_n(sum(!pre$included)), ")"),
                  "Standardized difference")
  out
}, note = paste0("Adults who answered the sleepiness question and have a valid Day 1 dietary recall, split by whether they ",
                 "have complete data on every model variable. Values are weighted (WTDRD1). Standardized differences ",
                 "above about 0.10 suggest meaningful imbalance, which would point to selection from the exclusions."))

# =============================================================================
# T10. Interaction tests (exploratory)
# =============================================================================
add_table("T10", "Table 10. Exploratory tests of effect modification by sex and by age", {
  # Continuous variables are centered and scaled before forming products: raw products such as
  # BMI x age have very large values and make the model numerically unstable. Centering and
  # scaling do not change the test of a product term when both main effects are in the model.
  analytic_z <- analytic
  for (cv in cont_spec$var) analytic_z[[cv]] <- as.numeric(scale(analytic[[cv]]))
  des_z <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTDRD1,
                     data = analytic_z, nest = TRUE)
  rows <- list()
  for (m in c("sex", "age")) {
    for (v in main5) {
      if (v == m) next
      fit <- svyolr(as.formula(paste0("sleep_quality ~ ", rhs_txt, " + ", v, ":", m)),
                    design = des_z)
      nm  <- setdiff(names(coef(fit)), names(coef(model)))
      w   <- wald_F(coef(fit), vcov(fit), nm, df_design)
      rows[[length(rows) + 1]] <- data.frame(
        Interaction = paste0(cont_spec$label[cont_spec$var == v], " x ", m),
        `F statistic` = sprintf("%.2f", w$F),
        `df (numerator, denominator)` = sprintf("%d, %.0f", as.integer(w$df1), w$df2),
        p_raw = w$p, check.names = FALSE, stringsAsFactors = FALSE)
    }
  }
  out <- do.call(rbind, rows)
  out$`p-value`      <- fmt_p(out$p_raw)
  out$`Holm-adjusted p` <- fmt_p(p.adjust(out$p_raw, "holm"))
  out$p_raw <- NULL
  out
}, note = paste0("Each row adds one product term (predictor x sex, or predictor x age) to the adjusted model and tests it with a ",
                 "design-based Wald F test (1 numerator df). These are exploratory: with ", df_design,
                 " design degrees of freedom power is limited, and Holm adjustment is across the 10 tests shown."))

# =============================================================================
# Export to Word and CSV
# =============================================================================
# CSVs exported first
for (id in names(tbls)) {
  utils::write.csv(tbls[[id]]$data, file.path(out_dir, paste0(id, ".csv")),
                   row.names = FALSE, na = "", fileEncoding = "UTF-8")
}

# flextable gives the nicest Word tables, but it needs several packages (e.g., xfun,
# gdtools) whose compiled files can be blocked on locked-down Windows machines
# ("Application Control policy has blocked this file"). If it cannot load, fall back
# to plain officer tables, which need fewer compiled packages.
use_flextable <- tryCatch({
  loadNamespace("flextable"); TRUE
}, error = function(e) {
  message("flextable could not be loaded (", conditionMessage(e), ").\n",
          "Using plain officer tables instead; the CSV files are unaffected.")
  FALSE
})

make_ft <- function(df, note = NULL, font = 8) {
  ft <- flextable::flextable(df)
  ft <- flextable::theme_booktabs(ft)
  ft <- flextable::fontsize(ft, size = font, part = "all")
  if (ncol(df) > 1) {
    ft <- flextable::align(ft, j = seq_len(ncol(df))[-1], align = "center", part = "all")
  }
  ft <- flextable::autofit(ft)
  if (!is.null(note)) {
    ft <- flextable::add_footer_lines(ft, values = note)
    ft <- flextable::fontsize(ft, size = font - 1, part = "footer")
    ft <- flextable::align(ft, align = "left", part = "footer")
  }
  ft
}

docx_file <- "nhanes_sleep_tables.docx"
word_ok <- tryCatch({
  doc <- officer::read_docx()
  # Landscape pages so wide tables fit (skipped silently on older versions of officer)
  try({
    doc <- officer::body_set_default_section(doc, officer::prop_section(
      page_size    = officer::page_size(orient = "landscape", width = 11, height = 8.5),
      page_margins = officer::page_mar(top = 0.7, bottom = 0.7, left = 0.7, right = 0.7,
                                       header = 0.3, footer = 0.3, gutter = 0)))
  }, silent = TRUE)
  
  doc <- officer::body_add_par(doc, "Daytime sleepiness, alcohol use, BMI, physical activity, diet quality and blood pressure: NHANES 2017-2018", style = "heading 1")
  doc <- officer::body_add_par(doc, sprintf(
    "U.S. adults aged 18 or older. Analytic sample n = %s (weighted N = %.1f million). Survey-weighted ordinal logistic regression using the Day 1 dietary weight; %d design degrees of freedom; confidence intervals and p-values use the t distribution. OR > 1 = higher odds of less daytime sleepiness.",
    fmt_n(nrow(analytic)), sum(weights(nhanes_design)) / 1e6, as.integer(df_design)), style = "Normal")
  
  for (id in names(tbls)) {
    tb  <- tbls[[id]]
    doc <- officer::body_add_par(doc, tb$title, style = "heading 2")
    if (use_flextable) {
      doc <- flextable::body_add_flextable(doc, make_ft(tb$data, tb$note))
    } else {
      doc <- officer::body_add_table(doc, tb$data, style = "table_template")
      if (!is.null(tb$note)) doc <- officer::body_add_par(doc, tb$note, style = "Normal")
    }
    doc <- officer::body_add_par(doc, "", style = "Normal")
  }
  print(doc, target = docx_file)
  TRUE
}, error = function(e) {
  message("Word export failed: ", conditionMessage(e),
          "\nThe CSV files in '", out_dir, "' contain every table and can be pasted into Word.")
  FALSE
})

expected <- c("T1", "T2", "T3", "T4", "T5", "T6", "T7a", "T7b", "T8", "T9a", "T9b", "T10")
failed   <- setdiff(expected, names(tbls))
if (word_ok) cat("\nWord document written to:", normalizePath(docx_file), "\n")
cat("CSV files written to:    ", normalizePath(out_dir), "\n")
cat("Tables built:", length(tbls), "of", length(expected),
    if (length(failed)) paste0("  (FAILED: ", paste(failed, collapse = ", "), ")") else "", "\n")


# =============================================================================
# NOTES FOR MULTI-CYCLE ANALYSIS (e.g., 2013-2018)
# =============================================================================
# If combining multiple 2-year cycles:
#   1. Download each cycle's XPT and FPED files separately
#   2. Stack with bind_rows() before merging
#   3. Divide WTDRD1 by number of cycles:
#      analytic$weight_adj = analytic$WTDRD1 / n_cycles
#   4. Use weight_adj in svydesign()
#   5. Cycle-specific FPED files from USDA:
#      2013-2014: fped_dr1tot_1314.sas7bdat
#      2015-2016: fped_dr1tot_1516.sas7bdat
#      2017-2018: fped_dr1tot_1718.sas7bdat
# =============================================================================

cat("\nAnalysis complete.\n")