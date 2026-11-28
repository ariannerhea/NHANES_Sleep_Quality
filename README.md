# NHANES Sleep Quality 
An analysis of what factors affect sleep quality using 2017-18 survey results. Covariates evaluated include body mass index (BMI), activity levels, diet quality, and blood pressure.

NOTE: this example is meant to showcase the author's technical and analytical reasoning abilities only. Results do not represent peer-reviewed research findings and should not be interpreted as
evidence for behavioral changes to improve sleep quality. Analysis is a work in progress and results are subject to change.

## Introduction
The National Health and Nutrition Examination Survey (NHANES) is the only national survey that collects data on dietary contributors (what people eat and drink), exam results, and lab tests
that affect the health of adult and child residents of the United States.  NHANES is conducted by the Centers for Disease Control (CDC) and dates back to the 1960s; continuous data collection has occured since 1999. Roughly 5000 adults and children are recruited to the study each year using US Census data, selected from statistically significant areas of the country, neighborhoods, and random household assignment. NHANES survey data includes interviews and questionnaires on health habits, diet, personal traits, social factors, and economic characteristics. It also includes health and dental exams, along with laboratory tests conducted by appropriately credentialed study staff. 

Among data collected, results include information on [sleep disorders](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/SLQ_J.htm), which asks questions regarding participant's usual sleep duration, interruptions, and waking time throughout the week. Information on [alcohol use](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/ALQ_J.htm), [blood pressure](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/BPX_J.htm), [dietary factors/nutrition](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/DBQ_J.htm), [body measurements](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/BMX_J.htm), [physical activity](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/PAQ_J.htm), and other [sociodemographic features](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/DEMO_J.htm) were analyzed as covariates to determine if any of these traits significantly impacted a participant's reported sleep quality. In order to effectively evaluate dietary quality, data from the US Department of Agriculture (USDA)'s Food Service Research Group (FSRG) was joined with NHANES survey results to categorize each food type and calculate a total [Healthy Eating Index (HEI) 2020 score](https://www.fns.usda.gov/cnpp/healthy-eating-index): the most recent index that assesses how well foods consumed align with recommendations from the Dietary Guidelines for Americans (Dietary Guidelines). 

The key question this analysis attempts to answer: is nutritional quality, BMI, physical activity levels, or blood pressure significantly associated with an NHANES participant's quality of sleep?

## Source Data
Data for this analysis comes from the CDC National Center for Health Statistics - Questionnaires, Datasets, and Related Documentation - [Continuous Data from 2017 - 2018](https://wwwn.cdc.gov/nchs/nhanes/continuousnhanes/default.aspx?BeginYear=2017). 

## Analysis

Below is a summary of key analytic definitions and decisions represented in this analysis:

**Outcome.** Sleep quality is measured with the NHANES sleep disorders question SLQ120: *how often do you feel overly sleepy during the day?* Responses are ordered from "Almost always" (16-30 times a month) through "Often," "Sometimes," and "Rarely" to "Never." This is a self-reported proxy for sleep quality, not a direct measure of sleep duration or sleep disorders.

**Predictors.** Alcohol use (average drinks per drinking day, coded 0 for non-drinkers), BMI (kg/m²), moderate recreational activity (minutes per day, coded 0 for adults who reported none), diet quality (HEI-2020 score, 0-100, calculated from the Day 1 dietary recall and USDA Food Patterns Equivalents data), and systolic blood pressure (mmHg). Age, sex, race/ethnicity, and income-to-poverty ratio were included as covariates.

**Sample.** Includes adults aged 18 or older who answered the sleepiness question, completed a valid Day 1 dietary recall, and had complete data on every model variable: **4,104 adults, representing about 211 million U.S. adults** (Table 1). Most exclusions came from the dietary recall requirement (869 adults) and missing income (11.8% of the remaining sample), systolic blood pressure (3.2%), and alcohol (3.3%) (Table 9a).

**Statistical model.** Because NHANES uses a complex, multistage sampling design, all estimates account for strata, primary sampling units, and survey weights (the Day 1 dietary weight, WTDRD1, because HEI-2020 relies on the Day 1 recall). Sleepiness was analyzed with a survey-weighted **proportional-odds (ordinal logistic) regression**, which uses all five response categories rather than collapsing them. Confidence intervals and p-values use the t-distribution with 15 design degrees of freedom (the number of PSUs minus the number of strata), which is wider and more conservative than normal-based intervals.

**Interpreting odds ratios.** The outcome is ordered from most to least sleepy, so **an odds ratio (OR) above 1 means higher odds of being in a *less* sleepy category (better sleep)**, and an OR below 1 means more sleepiness. Continuous predictors are reported per 1 standard deviation (SD) so effect sizes can be compared on one scale.

**Supporting analyses.**
- *Functional form:* BMI and systolic blood pressure were tested for nonlinear effects with 3-df natural splines; both were kept as linear terms in the final model (Table 7b, spline plots).
- *Multiple testing:* Holm and Benjamini-Hochberg (FDR) adjustments across the five main predictors (Table 6).
- *Sensitivity analyses:* a binary outcome (frequent vs. less frequent sleepiness), the MEC exam weight instead of the dietary weight, drinkers only, an alternative activity measure, and normal-based intervals (Table 7a).
- *Model checks:* an informal proportional-odds check using separate logistic models at each cutpoint (Table 8), and a comparison of included and excluded adults (Tables 9a-9b).
- *Effect modification:* exploratory tests of each main predictor by sex and by age (Table 10).

## Results

### Descriptive findings
- About **8% of U.S. adults report feeling overly sleepy "almost always,"** 21% "often," 35% "sometimes," 24% "rarely," and 12% "never." Roughly 29% report sleepiness at least 5 times per month (Table 2).
- In unadjusted comparisons, adults who were more often sleepy had higher average BMI (31.2 kg/m² for "almost always" and "often" vs. 27.9 for "never"), lower diet quality (HEI-2020 of 53.5 vs. 58.6), higher alcohol intake, and lower income (all p < 0.05). Systolic blood pressure and activity did not differ across categories (p = 0.20 and 0.84).

### Adjusted associations
Odds ratios are mutually adjusted and expressed per 1 SD of each predictor (OR > 1 = less daytime sleepiness). Holm and FDR p-values adjust for testing the five main predictors together.

| Predictor (1 SD) | Adjusted OR (95% CI) | p | Holm p | FDR p |
|---|---|---|---|---|
| BMI (+7.3 kg/m²) | 0.81 (0.69-0.96) | 0.016 | 0.081 | 0.055 |
| Diet quality (+12.3 HEI points) | 1.18 (1.03-1.35) | 0.022 | 0.088 | 0.055 |
| Alcohol (+2.2 drinks/drinking day) | 0.91 (0.81-1.02) | 0.097 | 0.290 | 0.161 |
| Moderate activity (+51 min/day) | 1.00 (0.88-1.12) | 0.932 | 1.000 | 0.932 |
| Systolic BP (+18 mmHg) | 0.99 (0.86-1.13) | 0.840 | 1.000 | 0.932 |

![Forest plot of adjusted odds ratios per 1 SD](figures/nhanes_forest_plot.png)

- **BMI.** Higher BMI was associated with more daytime sleepiness. Each 1 kg/m² was associated with about 3% lower odds of being in a less sleepy category (OR 0.972, 95% CI 0.951-0.994). In predicted-probability terms, the chance of being sleepy 5 or more times per month rose from 23.6% at BMI 22 to 32.1% at BMI 37 (Table 5), although these intervals overlap substantially (18.3-29.5% vs. 22.8-42.6%).
- **Diet quality.** Higher HEI-2020 scores were associated with less sleepiness (OR 1.013 per point; 1.18 per SD). The predicted probability of frequent sleepiness was 29.2% at the 25th percentile of diet quality (HEI 47) and 24.7% at the 75th percentile (HEI 64), again with overlapping intervals.
- **Alcohol.** Higher intake pointed toward more sleepiness (OR 0.91 per SD), but the interval includes 1 (p = 0.097).
- **Physical activity and blood pressure.** No association (OR 1.00 and 0.99 per SD, p = 0.93 and 0.84). Predicted probabilities were essentially flat across the activity and blood pressure ranges (Table 5).
- **After correcting for multiple testing,** neither BMI nor diet quality reached p < 0.05 (Holm p = 0.081 and 0.088; FDR p = 0.055 for both).

### Covariates
- **Sex:** women had 25% lower odds of being in a less sleepy category than men (OR 0.75, 0.61-0.92; p = 0.009). The predicted probability of frequent sleepiness was 33.1% for women vs. 27.1% for men.
- **Race/ethnicity:** jointly associated with sleepiness (F(5, 11) = 5.96, p = 0.007). Relative to Mexican American adults, Non-Hispanic White (OR 0.66, p = 0.005) and Other/Multiracial (OR 0.66, p = 0.024) adults reported more sleepiness, while Non-Hispanic Asian adults reported less (OR 1.44, p = 0.051).
- **Age and income:** not significantly associated after adjustment (p = 0.114 and 0.158).

### Modeling decision for BMI and blood pressure
Spline models did not show clear evidence of nonlinearity for either variable (BMI p = 0.072; systolic BP p = 0.221; Table 7b). In the BMI plot, the predicted probability of the "Often" category rises from roughly 17% at BMI 20-22 to about 26% by BMI 40-45 and then levels off, while the "Rarely" and "Never" probabilities fall. The 95% bands are wide and overlap across much of the range, so a straight line is a reasonable summary. For systolic blood pressure the curves are essentially flat in every category, consistent with the null linear result. The nonlinearity tests have limited power with 15 degrees of freedom, so this does not prove linearity. (Plot bands are simulated from the model's design-based covariance, with other predictors held at the median or reference values.)

![Predicted probability of each sleepiness category by BMI](figures/nhanes_bmi_spline_plot.png)

![Predicted probability of each sleepiness category by systolic blood pressure](figures/nhanes_sbp_spline_plot.png)

### Robustness
- The BMI result was stable in every sensitivity analysis (OR 0.78-0.83 per SD, all intervals below 1; Table 7a).
- The diet quality result was stable in direction (OR 1.15-1.21) but its interval just includes 1 when the outcome is collapsed to a binary indicator (1.15, 0.99-1.33).
- Activity and blood pressure remained null in every analysis, including an alternative activity measure that adds vigorous activity.
- Cutpoint-specific ORs for BMI (0.77-0.85), diet quality (1.15-1.25), and sex (0.65-0.80) were similar across cutpoints, supporting the proportional-odds assumption for the main predictors (Table 8). Two covariates did not behave proportionally: income (OR 1.34 at the first cutpoint, 0.83 at the last) and Non-Hispanic Asian race (0.67 to 2.11). Both are covariates rather than exposures, and the cutpoint-specific estimates are imprecise.

### Missing data
Excluded adults (n = 871 of 4,975 with a sleepiness answer and a valid dietary recall) were less often Non-Hispanic White (49% vs. 64%), had lower income (standardized difference 0.22), and were less likely to report sleepiness "often" (14% vs. 21%) (Table 9b). The differences are modest, but they mean results apply best to adults with complete data, and income is the main source of exclusion.
*(Table 1 shows 866 exclusions among 4,970 adults with a valid HEI-2020 score; Table 9a counts 871 among 4,975 adults because it also includes the 5 adults without a score.)*

### Exploratory interactions
Of 10 tests of effect modification, only **BMI x age** remained significant after Holm adjustment (F(1, 15) = 14.94, p = 0.002, Holm p = 0.015), meaning the association between BMI and sleepiness appears to differ by age. Diet quality x age (p = 0.020) and systolic BP x age (p = 0.030) were nominally significant but not after adjustment. No interactions with sex were significant.

## Interpretation and Next Steps

### Interpretation
- **In summary:** in 2017-2018 U.S. adults, **higher BMI and lower diet quality were each associated with more frequent daytime sleepiness, but the evidence is moderate, not strong.** Both associations have unadjusted p-values near 0.02 and are borderline (FDR p = 0.055) once the five main predictors are tested together. **Physical activity and systolic blood pressure showed no association,** and alcohol was suggestive but not significant.
- **Effect sizes are modest.** A 1 SD difference in BMI (about 7 kg/m²) corresponds to roughly 19% lower odds of being in a less sleepy category; the predicted share of frequently sleepy adults rises about 8 percentage points (23.6% to 32.1%) between BMI 22 and 37. A 1 SD difference in diet quality has a comparable effect in the opposite direction (OR 1.18).
- **Demographics matter as much as the main predictors.** Sex and race/ethnicity had stronger associations with sleepiness than any lifestyle factor.
- **The interaction of BMI with age** is the one exploratory finding that held up after correction. It should be treated as a hypothesis to test, because 10 interactions were examined and the direction has not yet been characterized.

### Limitations
- **Cross-sectional design.** This cannot show that BMI or diet quality cause sleepiness. The relationship could run the opposite direction (eg, sleepy adults may eat poorly or be less active), or both may reflect shared causes such as sleep apnea, depression, medications, or shift work, none of which are evaluated in this model.
- **Outcome.** SLQ120 measures self-reported daytime sleepiness, which is related to, but not the same as, sleep quality or duration.
- **Exposure measurement.** HEI-2020 is based on a single 24-hour recall and is noisy for usual intake. The activity variable counts only recreational moderate activity (not work or transportation), which may explain the null result. Alcohol combines drinking status and intensity in one variable.
- **Limited precision.** A single NHANES cycle has only 15 design degrees of freedom, so confidence intervals are wide and tests have limited power, particularly for interactions and nonlinearity.
- **Missing data.** About 17% of eligible adults were excluded for missing variables, mostly income, and differed modestly from the analytic sample.

### Next steps
1. **Evaluate additional NHANES cycles as pooled data** (eg, 2013-14 through 2017-18, dividing the weights by the number of cycles). This would increase the design degrees of freedom, narrow the confidence intervals, and give the BMI and diet findings a fair test, as well as the BMI x age interaction.
2. **Characterize the BMI x age interaction** by plotting predicted probabilities across BMI for younger, middle-aged, and older adults, and confirm it in pooled data before interpreting it.
3. **Evaluate other potential confounders:** depression (PHQ-9), smoking, sleep apnea or snoring items, sleep medication use, work schedule, and caffeine intake. These could explain some of the BMI and diet associations.
4. **Improve exposure measures:** use the average of two dietary recalls with the two-day weight (WTDR2D) to reduce noise in diet quality, add work and transport activity (or accelerometer data in cycles where available), and separate alcohol into drinker status and intensity.
5. **Try alternative sleep outcomes** (sleep duration, trouble sleeping, and other SLQ items) to check that findings are not specific to the daytime sleepiness question.
6. **Handle missing data formally,** for example with multiple imputation for income-to-poverty ratio, and check whether results change.
7. **Change the proportional-odds assumption for income and race/ethnicity** with a partial proportional-odds model, since the cutpoint checks suggest the effects differ across levels of sleepiness.

## Appendix: Tables

All tables referenced above are available as a single Word document and as individual CSV files in the `tables/` folder.

**Full set:** [nhanes_sleep_tables.docx](tables/nhanes_sleep_tables.docx) (all 12 tables, with titles and footnotes)

| Table | Description | CSV |
|---|---|---|
| Table 1 | Participant flow: construction of the analytic sample | [T1.csv](tables/T1.csv) |
| Table 2 | Weighted characteristics of U.S. adults by frequency of daytime sleepiness | [T2.csv](tables/T2.csv) |
| Table 3 | Crude and adjusted odds ratios for each predictor | [T3.csv](tables/T3.csv) |
| Table 4 | Omnibus (joint) test for each variable in the adjusted model | [T4.csv](tables/T4.csv) |
| Table 5 | Predicted probability of frequent daytime sleepiness at selected predictor values | [T5.csv](tables/T5.csv) |
| Table 6 | Multiple-testing adjustment (Holm and FDR) for the five main predictors | [T6.csv](tables/T6.csv) |
| Table 7a | Sensitivity of adjusted odds ratios (per 1 SD) to analytic choices | [T7a.csv](tables/T7a.csv) |
| Table 7b | Functional form of BMI and systolic blood pressure: linear term vs. natural spline | [T7b.csv](tables/T7b.csv) |
| Table 8 | Proportional-odds check: adjusted odds ratios at each cutpoint | [T8.csv](tables/T8.csv) |
| Table 9a | Missing data among adults with a sleepiness answer and a valid Day 1 dietary recall | [T9a.csv](tables/T9a.csv) |
| Table 9b | Adults included in vs. excluded from the analytic sample (weighted) | [T9b.csv](tables/T9b.csv) |
| Table 10 | Exploratory tests of effect modification/potential interaction by sex and by age | [T10.csv](tables/T10.csv) |

**Figures:** [Forest plot](figures/nhanes_forest_plot.png), [BMI spline plot](figures/nhanes_bmi_spline_plot.png), [systolic BP spline plot](figures/nhanes_sbp_spline_plot.png)
