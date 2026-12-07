# =============================================================================#
# SURVIVAL ANALYSIS PROJECT — SEER BREAST CANCER DATASET
# Course: Biostatistics (S408) | Dr. Wafaa Ibrahim
# Dataset: SEER Breast Cancer (4024 patients, 16 variables)
# =============================================================================#
# TIME VARIABLE  : Survival_Months  (1 – 107 months)
# EVENT VARIABLE : Status → Dead = 1 | Alive = 0 (censored)
# COVARIATES     : Age, Race, Marital Status, T/N/6th Stage, Grade,
#                  Anatomic Stage, Tumor Size, Estrogen Status,
#                  Progesterone Status, Regional Node Examined,
#                  Regional Node Positive
# =============================================================================#


# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1 — DATA HANDLING ----
# ══════════════════════════════════════════════════════════════════════════════

# ── 1.1  Install Packages (run ONCE only) ────────────────────────────────────
# These packages provide all tools used in the analysis:
#   survival   → core survival-analysis functions (Surv, survfit, coxph, survdiff)
#   survminer  → publication-quality KM plots (ggsurvplot)
#   ggplot2    → general-purpose plotting used in descriptive section
#   dplyr      → data wrangling (mutate, recode, case_when, rename)
#   janitor    → clean_names() for consistent column naming
#   tableone   → CreateTableOne() produces Table 2 (baseline characteristics)
# install.packages(c("survival", "survminer", "ggplot2",
#                    "dplyr", "janitor", "tableone", "car"))


# ── 1.2  Load Packages ───────────────────────────────────────────────────────
library(survival)    # Surv(), survfit(), coxph(), survdiff()
library(survminer)   # ggsurvplot() — KM plots with risk tables
library(ggplot2)     # base plotting for descriptive figures
library(dplyr)       # data wrangling (mutate, recode, case_when)
library(janitor)     # clean_names() for consistent column naming
library(tableone)    # CreateTableOne() — Table 2 baseline characteristics


# ── 1.3  Import Raw Data ─────────────────────────────────────────────────────
df <- read.csv("SEER Breast Cancer Dataset.csv",
               stringsAsFactors = FALSE)

dim(df)        # Expected: 4024 rows × 16 columns
head(df, 3)    # Quick preview of first three rows
str(df)        # Variable types — used to plan recoding steps below


# ── 1.4  Data Cleaning (Report §1.4) ─────────────────────────────────────────
# STEP 1: Standardise column names — replace dots with underscores
names(df) <- gsub("\\.", "_", names(df))
names(df)

# STEP 2: Drop the empty trailing column introduced by CSV export
df$X <- NULL
names(df)

# STEP 3: Create binary Event indicator from the Status variable
#   Dead  → Event = 1 (the event of interest occurred)
#   Alive → Event = 0 (right-censored; patient was alive at last follow-up)
# Result reported in §1.4: Dead = 616 (15.3%), Alive = 3408 (84.7%)
df$Event <- ifelse(df$Status == "Dead", 1L, 0L)

table(df$Event)              # 0 = 3408 Alive | 1 = 616 Dead
summary(df$Survival_Months)  # TIME variable: range 1–107 months

# ── 1.5  Recode & Factor All Categorical Variables ───────────────────────────
# Reference categories are set to clinically meaningful baselines
# so that hazard ratios in the Cox model are interpretable.
# All recoding choices are described in the Data Dictionary (Table 1.3).

str(df)
lapply(df, table)   # inspect raw category labels before recoding

# STEP 4: Race — shorten the long "Other" label for plot legibility
df$Race <- dplyr::case_match(df$Race,
                             "Other (American Indian/AK Native, Asian/Pacific Islander)" ~ "Other",
                             .default = df$Race)
# Reference category: White (largest group, 84.8% of sample — Table 2)
df$Race <- factor(df$Race, levels = c("White", "Black", "Other"))

# STEP 5: Marital Status — collapse 5 raw levels → 4 interpretable groups
#   "Divorced" and "Separated" are combined into "Div/Sep" due to clinical similarity
# Reference category: Married (65.7% of sample — Table 2)
df$Marital_Status <- dplyr::case_when(
  df$Marital_Status == "Married (including common law)" ~ "Married",
  df$Marital_Status == "Single (never married)"        ~ "Single",
  df$Marital_Status == "Widowed"                       ~ "Widowed",
  df$Marital_Status %in% c("Divorced", "Separated")   ~ "Div/Sep",
  .default = df$Marital_Status
)
df$Marital_Status <- factor(df$Marital_Status,
                            levels = c("Married", "Single", "Widowed", "Div/Sep"))

# STEP 6: Tumor Stage (T Stage) — ordered T1 → T4
# Reference category: T1 (smallest tumours; 39.8% of sample)
df$T_Stage <- factor(df$T_Stage, levels = c("T1", "T2", "T3", "T4"))

# STEP 7: Nodal Stage (N Stage) — ordered N1 → N3
# Reference category: N1 (fewest positive nodes; 67.9% of sample)
df$N_Stage <- factor(df$N_Stage, levels = c("N1", "N2", "N3"))

# STEP 8: 6th Stage (AJCC Overall Stage) — ordered IIA → IIIC
df$X6th_Stage <- factor(df$X6th_Stage,
                        levels = c("IIA", "IIB", "IIIA", "IIIB", "IIIC"))

# STEP 9: Tumor Grade — extract simple label from long string
# Reference category: Grade I (best differentiated; 13.5% of sample)
df$Grade <- case_when(
  grepl("Grade I$",  df$Grade) ~ "Grade I",
  grepl("Grade II$", df$Grade) ~ "Grade II",
  grepl("Grade III", df$Grade) ~ "Grade III",
  grepl("Grade IV",  df$Grade) ~ "Grade IV"
)
df$Grade <- factor(df$Grade,
                   levels = c("Grade I", "Grade II", "Grade III", "Grade IV"))

# STEP 10: Anatomic Stage and Receptor Status
# Anatomic Stage — Reference: Regional (97.7% of sample)
# Estrogen/Progesterone Status — Reference: Positive (majority group)
df$A_Stage             <- factor(df$A_Stage,
                                  levels = c("Regional", "Distant"))
df$Estrogen_Status     <- factor(df$Estrogen_Status,
                                  levels = c("Positive", "Negative"))
df$Progesterone_Status <- factor(df$Progesterone_Status,
                                  levels = c("Positive", "Negative"))

# Rename for consistency throughout the script
df <- dplyr::rename(df,
                    Anatomic_stage      = A_Stage,
                    Estrogen_status     = Estrogen_Status,
                    Progesterone_status = Progesterone_Status)

df$Status <- factor(df$Status, levels = c("Alive", "Dead"))

names(df)

# STEP 11: Age Groups — for stratified KM analysis (Figure 2.1)
# Cut-points: 30–40, 41–50, 51–60, 61–69 years
df$Age_Group <- cut(df$Age,
                    breaks = c(29, 40, 50, 60, 70),
                    labels = c("30-40", "41-50", "51-60", "61-69"),
                    right  = TRUE)
table(df$Age_Group)

# STEP 11 (verification): Confirm zero missing values and zero duplication
# Report 1.4: "A final check confirmed zero missing values and zero duplication
# across all 15 variables; no imputation was required."
colSums(is.na(df))   # All zeros expected
str(df)


# ── 1.6  Data Dictionary (Table 1.3 in Report) ───────────────────────────────
# Printed here for reference; matches Table 1.3 exactly.
cat("
====================================================
DATA DICTIONARY — SEER Breast Cancer Dataset
====================================================
Variable                Type        Description
----------------------------------------------------
Age                     Numeric     Age at diagnosis (years, 30–69)
Race                    Categorical White | Black | Other
Marital_Status          Categorical Married | Single | Widowed | Div/Sep
T_Stage                 Categorical Tumor size staging: T1–T4
N_Stage                 Categorical Lymph node involvement: N1–N3
X6th_Stage              Categorical Overall cancer stage: IIA–IIIC
Grade                   Categorical Tumor differentiation: Grade I–IV
Anatomic_stage          Categorical Regional | Distant
Tumor_Size              Numeric     Tumor diameter (mm), range 1–140
Estrogen_status         Categorical ER receptor: Positive | Negative
Progesterone_status     Categorical PR receptor: Positive | Negative
Regional_Node_Examined  Numeric     Number of lymph nodes examined, 1–61
Reginol_Node_Positive   Numeric     Number of positive lymph nodes, 1–46
Survival_Months         Numeric     Follow-up time (months) — TIME variable, 1–107
Status                  Categorical Alive | Dead
Event                   Binary      1 = Dead | 0 = Alive (censored)
====================================================
")


# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2 — DESCRIPTIVE STATISTICS ----
# ══════════════════════════════════════════════════════════════════════════════

# ── 2.1  Table 2 — Baseline Characteristics by Survival Status ───────────────
# This produces the full Table 2 in the report:
# "Baseline Characteristics of SEER Breast Cancer Patients by Survival Status"
# Continuous variables shown as Mean (SD); categorical as N (%).
# All p-values from this table confirm statistical justification for
# inclusion of all covariates in the Cox model (all p < 0.05).

vars_table <- c("Age", "Race", "Marital_Status", "T_Stage", "N_Stage",
                "X6th_Stage", "Grade", "Anatomic_stage", "Tumor_Size",
                "Estrogen_status", "Progesterone_status",
                "Regional_Node_Examined", "Reginol_Node_Positive",
                "Survival_Months")

tab1 <- CreateTableOne(
  vars       = vars_table,
  strata     = "Status",      # split columns: Alive vs Dead
  data       = df,
  addOverall = TRUE           # adds overall column (N = 4024)
)
print(tab1, showAllLevels = TRUE,
      formatOptions = list(big.mark = ","))

# Export — matches Table 2 in the report
tab1_df <- print(tab1, showAllLevels = TRUE, printToggle = FALSE)
write.csv(tab1_df, "Table1_Baseline.csv")

# ── 2.2  Numeric Summaries ────────────────────────────────────────────────────
# Key values referenced in the report's descriptive commentary:
#   Age:                  Mean 53.97 (SD 8.96) — deaths 55.15 vs survivors 53.76
#   Tumor Size:           Mean 30.47 mm — deaths 37.14 vs survivors 29.27
#   Survival Months:      Mean 71.30 — deaths 45.61 vs survivors 75.94
#   Nodes Examined:       Mean 14.36 — deaths 15.02 vs survivors 14.24
#   Nodes Positive:       Mean 4.16  — deaths 7.24  vs survivors 3.60
summary(df[, c("Age", "Tumor_Size", "Survival_Months",
               "Regional_Node_Examined", "Reginol_Node_Positive")])


# ── 2.3  Event Chart (Figure 1 in Report) ────────────────────────────────────
# Shows each patient's follow-up time as a horizontal line.
# Shape at line-end indicates outcome: triangle = died, circle = censored.
# A random sample of 200 patients is drawn for visual clarity.
# set.seed(42) ensures this sample is reproducible across runs.

set.seed(42)
df$id     <- seq_len(nrow(df))
df_sample <- df[sample(nrow(df), 200), ]
df_sample <- df_sample[order(df_sample$Survival_Months), ]
df_sample$id_plot <- seq_len(nrow(df_sample))
df_sample$failure <- factor(df_sample$Event,
                             levels = c(0, 1),
                             labels = c("Censored (Alive)", "Died"))

event_chart <- ggplot(df_sample,
                      aes(x = Survival_Months, y = id_plot)) +
  geom_segment(aes(x = 0, xend = Survival_Months,
                   y = id_plot, yend = id_plot),
               color = "lightsteelblue") +
  geom_point(aes(shape = failure, color = failure), size = 2) +
  scale_shape_manual(values = c(16, 17)) +
  scale_color_manual(values = c("steelblue4", "firebrick")) +
  labs(title    = "Event Chart — SEER Breast Cancer Survival",
       subtitle = "Sample of 200 patients ordered by survival time",
       x        = "Survival Time (months)",
       y        = "Patient (ordered)",
       shape    = "Outcome", color = "Outcome",
       caption  = "SEER Breast Cancer Dataset") +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank())

print(event_chart)
ggsave("Fig1_EventChart.png", event_chart,
       width = 8, height = 6, dpi = 300)


# ── 2.4  Distribution Plots (Figures 2.1 & 2.2 in Report) ────────────────────

# Figure 2.1 — Age Distribution by Survival Status
# Report finding: deaths peak after age 50–55; most survivors cluster around 50.
# Mean age: 55.15 (dead) vs. 53.76 (alive); statistically significant (p < 0.001).
p_age <- ggplot(df, aes(x = Age, fill = Status)) +
  geom_histogram(binwidth = 2, position = "dodge", alpha = 0.8) +
  scale_fill_manual(values = c("Alive" = "steelblue", "Dead" = "firebrick")) +
  labs(title = "Age Distribution by Survival Status",
       x = "Age (years)", y = "Count", fill = "Status") +
  theme_minimal()
print(p_age)
ggsave("Fig2_AgeDistribution.png", p_age, width = 7, height = 5, dpi = 300)

# Figure 2.2 — Tumor Size Boxplot by Survival Status
# Report finding: median tumor size higher in deaths (37.14 mm vs. 29.27 mm).
# Confirms larger tumor size is associated with poorer survival outcomes.
p_tumor <- ggplot(df, aes(x = Status, y = Tumor_Size, fill = Status)) +
  geom_boxplot(alpha = 0.7, outlier.shape = 21) +
  scale_fill_manual(values = c("Alive" = "steelblue", "Dead" = "firebrick")) +
  labs(title = "Tumor Size by Survival Status",
       x = "Status", y = "Tumor Size (mm)") +
  theme_minimal() + theme(legend.position = "none")
print(p_tumor)
ggsave("Fig3_TumorSize.png", p_tumor, width = 6, height = 5, dpi = 300)


# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3 — KAPLAN–MEIER SURVIVAL ANALYSIS ----
# ══════════════════════════════════════════════════════════════════════════════
# The Kaplan-Meier (KM) estimator is a non-parametric method for estimating
# survival probability over time. It requires no distributional assumptions.
# Censored patients (alive at last follow-up) appear as "+" tick marks on curves.
# conf.type = "log-log" is recommended for better CI coverage with skewed data.


# ── 3.1  Overall KM Estimate (Figure 3.1 in Report) ──────────────────────────
# Report finding:
#   - 107-month follow-up; 616 deaths / 4024 patients → mortality rate 15.3%
#   - Median survival NOT reached (KM curve stays above 0.50 throughout)
#   - Survival probability at month 100 ≈ 79%
#   - By month 50: n at risk dropped from 4024 → 3436 (right-censoring visible)
km_overall <- survfit(Surv(Survival_Months, Event) ~ 1,
                      conf.type = "log-log", data = df)
summary(km_overall)   # full table: time, n.risk, n.event, survival, CI
km_overall            # overall median survival + 95% CI

km_plot_overall <- ggsurvplot(
  km_overall, data = df,
  title             = "Kaplan-Meier Overall Survival\nSEER Breast Cancer Dataset",
  xlab              = "Survival Time (months)",
  ylab              = "Survival Probability",
  surv.median.line  = "hv",        # horizontal+vertical lines at median
  conf.int          = TRUE,
  risk.table        = TRUE,        # number at risk table below the curve
  risk.table.height = 0.25,
  ggtheme           = theme_minimal(),
  palette           = "steelblue",
  caption           = "SEER Breast Cancer Dataset"
)
print(km_plot_overall)
png("Fig4_KM_Overall.png", width = 2400, height = 2000, res = 300)
print(km_plot_overall)
dev.off()


# ── 3.2  KM by Anatomic Stage (Figure 3.2 in Report) ─────────────────────────
# Anatomic Stage (Report s 3.2):
#   Regional = tumor spread to lymph nodes only (n = 3932, 97.7%)
#   Distant  = tumor spread to other organs   (n = 92,   2.3%)
# Report finding:
#   - Distant stage: survival probability ≈ 55% at end of follow-up
#   - Regional stage: survival probability ≈ 79% at end of follow-up
#   - pval = TRUE overlays the log-rank p-value on the plot
km_astage <- survfit(Surv(Survival_Months, Event) ~ Anatomic_stage,
                     conf.type = "log-log", data = df)
km_astage   # median per group

km_plot_astage <- ggsurvplot(
  km_astage, data = df,
  pval              = TRUE,         # displays log-rank p-value on plot
  pval.method       = TRUE,
  title             = "KM Survival by Anatomic Stage",
  xlab              = "Survival Time (months)",
  ylab              = "Survival Probability",
  surv.median.line  = "hv",
  conf.int          = TRUE,
  risk.table        = TRUE,
  risk.table.height = 0.25,
  legend.title      = "A Stage",
  legend.labs       = c("Regional", "Distant"),
  palette           = c("steelblue4", "firebrick"),
  ggtheme           = theme_minimal(),
  caption           = "SEER Breast Cancer Dataset"
)
print(km_plot_astage)
png("Fig5_KM_AStage.png", width = 2400, height = 2200, res = 300)
print(km_plot_astage)
dev.off()

# ── 3.3  Log-Rank Test: Anatomic Stage (Report s 4.1) ─────────────────────────
# H0: survival distributions are equal between Regional and Distant groups
# Report finding: χ²(1) = 47.6, p = 5 × 10⁻¹²
#   Distant: 35 observed vs. 11.7 expected → far more deaths than expected
#   Regional: 581 observed vs. 604.3 expected → fewer deaths than expected
# Conclusion: Anatomic stage is a strong, highly reliable prognostic factor.
lr_astage <- survdiff(Surv(Survival_Months, Event) ~ Anatomic_stage, data = df)
lr_astage


# ── 3.4  KM by Race + Log-Rank (Figures 3.3 & 4.2 in Report) ───────────────
# Report finding (s 3.3):
#   - All racial groups start with similar curves in first 12 months
#   - After month 12, curves diverge:
#       Black patients: ≈ 69% survival at end (worst outcome)
#       White patients: ≈ 81% survival
#       Other patients: ≈ 86% survival (best outcome)
km_race <- survfit(Surv(Survival_Months, Event) ~ Race,
                   conf.type = "log-log", data = df)
km_race

km_plot_race <- ggsurvplot(
  km_race, data = df,
  pval              = TRUE,
  pval.method       = TRUE,
  title             = "KM Survival by Race",
  xlab              = "Survival Time (months)",
  ylab              = "Survival Probability",
  conf.int          = FALSE,        # omitted for clarity with 3 groups
  risk.table        = TRUE,
  risk.table.height = 0.28,
  legend.title      = "Race",
  palette           = c("steelblue4", "firebrick", "darkgreen"),
  ggtheme           = theme_minimal(),
  caption           = "SEER Breast Cancer Dataset"
)
print(km_plot_race)
png("Fig6_KM_Race.png", width = 2400, height = 2200, res = 300)
print(km_plot_race)
dev.off()

# Log-Rank Test for Race (Report s4.2):
# H0: survival distributions are equal across racial groups
# Report finding: χ²(2) = 31.0, p = 2 × 10⁻⁷
#   Black: 73 observed vs. 41.2 expected → disproportionately more deaths
#   White: 510 observed vs. 524.3 expected → slightly fewer deaths than expected
#   Other: 33 observed vs. 50.5 expected → fewer deaths than expected
# Conclusion: Race is a significant prognostic factor warranting multivariate adjustment.
lr_race <- survdiff(Surv(Survival_Months, Event) ~ Race, data = df)
lr_race
# Conclusion: Race is a significant prognostic factor warranting multivariate adjustment.
lr_race <- survdiff(Surv(Survival_Months, Event) ~ Race, data = df)
lr_race


# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4 — KM BY ER/PR STATUS & GRADE + LOG-RANK SUMMARY----
# ══════════════════════════════════════════════════════════════════════════════

# ── 4.1  KM by Estrogen Receptor Status (Figure 3.4 in Report) ───────────────
# Report finding (S 3.4):
#   - ER-positive curve remains consistently higher throughout follow-up
#   - ER-negative curve declines steeply (higher event rate, worse prognosis)
#   - Separation appears early and persists — suggesting time-varying effect
#     (this will be formally tested via Schoenfeld residuals in §5.3)
km_er <- survfit(Surv(Survival_Months, Event) ~ Estrogen_status,
                 conf.type = "log-log", data = df)
km_er

km_plot_er <- ggsurvplot(
  km_er, data = df,
  pval              = TRUE,
  pval.method       = TRUE,
  title             = "KM Survival by Estrogen Receptor Status",
  xlab              = "Survival Time (months)",
  ylab              = "Survival Probability",
  surv.median.line  = "hv",
  conf.int          = TRUE,
  risk.table        = TRUE,
  risk.table.height = 0.25,
  legend.title      = "ER Status",
  legend.labs       = c("Positive", "Negative"),
  palette           = c("steelblue4", "firebrick"),
  ggtheme           = theme_minimal(),
  caption           = "SEER Breast Cancer Dataset"
)
print(km_plot_er)
png("Fig7_KM_EstrogenStatus.png", width = 2400, height = 2200, res = 300)
print(km_plot_er)
dev.off()


# ── 4.2  KM by Progesterone Receptor Status (Figure 3.5 in Report) ───────────
# Report finding (S 3.5):
#   - PR-positive curve stays above PR-negative throughout follow-up
#   - PR-negative declines more rapidly → worse outcomes, higher event frequency
#   - PR positivity associated with more favorable prognosis
#   - Like ER, will be formally tested with log-rank test and PH assumption check
km_pr <- survfit(Surv(Survival_Months, Event) ~ Progesterone_status,
                 conf.type = "log-log", data = df)
km_pr

km_plot_pr <- ggsurvplot(
  km_pr, data = df,
  pval              = TRUE,
  pval.method       = TRUE,
  title             = "KM Survival by Progesterone Receptor Status",
  xlab              = "Survival Time (months)",
  ylab              = "Survival Probability",
  surv.median.line  = "hv",
  conf.int          = TRUE,
  risk.table        = TRUE,
  risk.table.height = 0.25,
  legend.title      = "PR Status",
  legend.labs       = c("Positive", "Negative"),
  palette           = c("steelblue4", "firebrick"),
  ggtheme           = theme_minimal(),
  caption           = "SEER Breast Cancer Dataset"
)
print(km_plot_pr)
png("Fig8_KM_ProgesteroneStatus.png", width = 2400, height = 2200, res = 300)
print(km_plot_pr)
dev.off()


# ── 4.3  KM by Tumor Grade (Figure 3.6 in Report) ────────────────────────────
# Report finding (S 3.6):
#   - Clear gradient: Grade I (best) → Grade IV (worst) survival
#   - Grade I: highest survival; Grade IV: lowest (but very small group, n = 19)
#   - Consistent with more aggressive biological behaviour of higher-grade tumours
#   - Grade IV interpretation should be cautious due to small sample size
km_grade <- survfit(Surv(Survival_Months, Event) ~ Grade,
                    conf.type = "log-log", data = df)
km_grade

km_plot_grade <- ggsurvplot(
  km_grade, data = df,
  pval              = TRUE,
  pval.method       = TRUE,
  title             = "KM Survival by Tumor Grade",
  xlab              = "Survival Time (months)",
  ylab              = "Survival Probability",
  conf.int          = FALSE,        # omitted for cleaner 4-group plot
  risk.table        = TRUE,
  risk.table.height = 0.30,
  legend.title      = "Grade",
  palette           = c("steelblue4", "dodgerblue", "firebrick", "darkred"),
  ggtheme           = theme_minimal(),
  caption           = "SEER Breast Cancer Dataset"
)
print(km_plot_grade)
png("Fig9_KM_Grade.png", width = 2400, height = 2400, res = 300)
print(km_plot_grade)
dev.off()


# ── 4.4  Log-Rank Tests (Table 4 in Report) ──────────────────────────────────
# The log-rank test compares survival distributions across groups.
# H0 for each test: survival is equal across all levels of the variable.
# All tests reported in Table 4 of the report.

# ER Status (S 4.3): χ²(1) = 172, p < 2×10⁻¹⁶
#   ER-positive: fewer observed events than expected → better survival
#   ER-negative: more observed events than expected → worse survival
lr_er <- survdiff(Surv(Survival_Months, Event) ~ Estrogen_status,    data = df)

# PR Status (S 4.4): χ²(1) = 134, p < 2×10⁻¹⁶
#   PR-positive: fewer events than expected → better survival
#   PR-negative: more events than expected  → worse survival
lr_pr <- survdiff(Surv(Survival_Months, Event) ~ Progesterone_status, data = df)

# Tumor Grade (S 4.5): χ²(3) = 112, p < 2×10⁻¹⁶
#   Grade I & II: fewer events than expected → better survival
#   Grade III & IV: more events than expected → worse survival
lr_grade <- survdiff(Surv(Survival_Months, Event) ~ Grade,            data = df)

# T Stage (S 4.6): χ²(3) = 108, p < 2×10⁻¹⁶
lr_tstage <- survdiff(Surv(Survival_Months, Event) ~ T_Stage,         data = df)

# N Stage (S 4.6): χ²(2) = 299, p < 2×10⁻¹⁶
#   N1: far fewer events than expected → best survival
#   N3: far more events than expected  → worst survival
#   Lymph node involvement is among the strongest prognostic factors identified.
lr_nstage <- survdiff(Surv(Survival_Months, Event) ~ N_Stage,         data = df)

lr_er ; lr_pr ; lr_grade ; lr_tstage ; lr_nstage


# ── 4.5  Combined Log-Rank Summary Table (Table 4 in Report) ─────────────────
# Helper function: extracts χ², df, and p-value from any survdiff object
get_lr <- function(obj, label) {
  chi  <- obj$chisq
  df_v <- length(obj$n) - 1
  p    <- pchisq(chi, df = df_v, lower.tail = FALSE)
  data.frame(Variable    = label,
             Chi_sq      = round(chi, 3),
             df          = df_v,
             p_value     = round(p, 4),
             Significant = ifelse(p < 0.05, "Yes ***", "No"))
}

# Assembles all log-rank results into one table — matches Table 4 in the report
lr_summary <- rbind(
  get_lr(lr_astage,  "A Stage"),
  get_lr(lr_race,    "Race"),
  get_lr(lr_er,      "Estrogen Status"),
  get_lr(lr_pr,      "Progesterone Status"),
  get_lr(lr_grade,   "Tumor Grade"),
  get_lr(lr_tstage,  "T Stage"),
  get_lr(lr_nstage,  "N Stage")
)

print(lr_summary)
write.csv(lr_summary, "Table2_LogRank_Results.csv", row.names = FALSE)


# ══════════════════════════════════════════════════════════════════════════════
# SECTION 5 — COX PROPORTIONAL HAZARDS REGRESSION----
# ══════════════════════════════════════════════════════════════════════════════
# The Cox PH model estimates the effect of multiple covariates on the hazard
# of death simultaneously, making minimal distributional assumptions.
# Hazard Ratio (HR) > 1 → increased risk of death compared to reference
# Hazard Ratio (HR) < 1 → decreased risk of death compared to reference

names(df)   # confirm column names before model fitting

# ── 5.1  Full Cox Proportional Hazards Model (Table 5.1 in Report) ───────────
# All 12 candidate variables included simultaneously.
# Report finding: C-index = 0.744 (acceptable discrimination)
# Overall model: Likelihood Ratio Test p < 0.001
#
# Significant predictors found (p < 0.05):
#   T2, T4 (T Stage); N2, N3 (N Stage); Grade II–IV; ER Negative;
#   PR Negative; Age; Black race; Other race; Div/Sep marital status;
#   Regional Nodes Examined; Positive Regional Nodes
#
# Non-significant (removed in reduced model):
#   Anatomic Stage Distant; T3; Tumor Size;
#   Single, Widowed (marital status categories)
cox_full <- coxph(
  Surv(Survival_Months, Event) ~
    Anatomic_stage + T_Stage + N_Stage + Grade +
    Estrogen_status + Progesterone_status +
    Age + Race + Marital_Status + Tumor_Size +
    Regional_Node_Examined + Reginol_Node_Positive,
  data = df
)
summary(cox_full)
# Output interpretation:
#   coef          → log hazard ratio (β coefficient in Table 5.1)
#   exp(coef)     → Hazard Ratio (HR)
#   lower/upper   → 95% CI for HR
#   Pr(>|z|)      → p-value (Wald test per predictor)
#   Concordance   → C-statistic (discrimination ability)
#   LRT, Wald, Score → overall model significance tests


# ── 5.2  Reduced Cox Model (Table 5.2 in Report) ─────────────────────────────
# Constructed by removing non-significant variables from the full model:
#   Removed: Anatomic_stage, Tumor_Size (p > 0.05 in full model)
# Clinically relevant marital status categories retained even if non-significant.
# Purpose: improve parsimony, reduce overfitting, without losing predictive power.
# Report finding: C-index = 0.744 (unchanged from full model)
# → Removing non-significant variables did not reduce model quality.
cox_reduced <- coxph(
  Surv(Survival_Months, Event) ~
    T_Stage +
    N_Stage +
    Grade +
    Estrogen_status +
    Progesterone_status +
    Age +
    Race +
    Marital_Status +
    Regional_Node_Examined +
    Reginol_Node_Positive,
  data = df
)
summary(cox_reduced)


# ── 5.3  Proportional Hazards Assumption Check (Table 5.3 in Report) ─────────
# The Cox model requires that hazard ratios remain constant over time (PH assumption).
# Tested using Schoenfeld residuals:
#   p > 0.05 per variable → PH assumption holds for that variable
#   p < 0.05 per variable → violation of PH assumption for that variable
#   Global p < 0.05       → overall violation of PH assumption
#
# Report finding (Table 5.3):
#   Estrogen_status:     χ²(1) = 29.925, p < 0.001 → PH VIOLATED
#   Progesterone_status: χ²(1) = 32.532, p < 0.001 → PH VIOLATED
#   GLOBAL:              χ²(18) = 46.483, p < 0.001 → overall PH VIOLATED
#
# Interpretation: The effects of ER and PR status on survival are NOT constant
# over time → biased HR estimates in standard Cox model.
# Solution: Stratified Cox model (§5.4), stratifying on ER and PR status.
ph_test <- cox.zph(cox_reduced)
print(ph_test)   # per-variable + global p-values

png("Fig11_Schoenfeld_Residuals.png", width = 2800, height = 2400, res = 300)
par(mfrow = c(3, 2))
plot(ph_test)   # visual check — non-horizontal lines indicate violation
dev.off()


# ══════════════════════════════════════════════════════════════════════════════
# BONUS — SECTION 5.4: FINAL STRATIFIED COX MODEL ----
# ══════════════════════════════════════════════════════════════════════════════
# To address the PH violations for Estrogen_status and Progesterone_status,
# a stratified Cox model is fitted.
# Stratification allows the baseline hazard to vary across hormone receptor
# groups while preserving valid estimation of all remaining covariate effects.
# HR estimates for stratified variables are NOT produced (by design).
#
# Report finding: C-index = 0.709 (slightly lower than reduced model's 0.744,
# but preferred because the PH assumption is now satisfied — Table 5.5).

cox_final <- coxph(
  Surv(Survival_Months, Event) ~
    T_Stage +
    N_Stage +
    Grade +
    Age +
    Race +
    Marital_Status +
    Regional_Node_Examined +
    Reginol_Node_Positive +
    strata(Estrogen_status) +       # baseline hazard allowed to differ by ER group
    strata(Progesterone_status),    # baseline hazard allowed to differ by PR group
  data = df
)

summary(cox_final)
# Key findings from Table 5.4 (Report S 5.4.2):
#   T4 vs T1:      HR = 2.44 (95% CI: 1.70–3.49) → 2.4× higher hazard
#   N3 vs N1:      HR = 1.83 (95% CI: 1.29–2.59) → 1.8× higher hazard
#   Grade IV vs I: HR = 4.56 (95% CI: 2.18–9.56) → 4.6× higher hazard
#   Age (per year): HR = 1.020 → 2% increase in hazard per additional year
#   Black vs White: HR = 1.48 (95% CI: 1.15–1.90) → significantly worse survival
#   Other vs White: HR = 0.69 (95% CI: 0.49–0.99) → significantly better survival
#   Div/Sep vs Married: HR = 1.25 (95% CI: 1.01–1.56) → significantly worse survival
#   Nodes Examined (per node): HR = 0.97 → protective (more examination = better prognosis)
#   Nodes Positive (per node):  HR = 1.06 → increased hazard with each additional positive node


# ── 5.4.1  Assumption 1: PH Assumption for Final Model (Table 5.5 in Report) ──
# After stratification, the global Schoenfeld test should be non-significant.
# Report finding: Global p = 0.98 → PH assumption satisfied for all remaining covariates.
cox.zph(cox_final)


# ── 5.4.2  Assumption 2: Linearity of Continuous Variables (S 5.4.1.2) ─────────
# Cox regression assumes continuous predictors have a LINEAR relationship
# with the log hazard. Assessed using Martingale residual plots:
#   LOWESS curve approximately flat/horizontal → linearity holds
#   Strong curves or systematic patterns → possible nonlinearity
#
# Report finding: "No clear systematic pattern or strong deviation from linearity"
# for Age, Regional Nodes Examined, and Positive Regional Nodes.
martingale_resid <- residuals(cox_final, type = "martingale")

png("Martingale_Residual_Plots.png", width = 3000, height = 2200, res = 300)
par(mfrow = c(2, 2))

plot(df$Age, martingale_resid,
     xlab = "Age", ylab = "Martingale Residuals",
     main = "Linearity Check: Age")
lines(lowess(df$Age, martingale_resid), col = "red", lwd = 2)

plot(df$Regional_Node_Examined, martingale_resid,
     xlab = "Regional Nodes Examined", ylab = "Martingale Residuals",
     main = "Linearity Check: Regional Nodes Examined")
lines(lowess(df$Regional_Node_Examined, martingale_resid), col = "red", lwd = 2)

plot(df$Reginol_Node_Positive, martingale_resid,
     xlab = "Positive Regional Nodes", ylab = "Martingale Residuals",
     main = "Linearity Check: Positive Regional Nodes")
lines(lowess(df$Reginol_Node_Positive, martingale_resid), col = "red", lwd = 2)

dev.off()


# ── 5.4.3  Assumption 3: Multicollinearity (S 5.4.1.3) ───────────────────────
# High correlation between predictors distorts coefficient estimates.
# Assessed using Variance Inflation Factors (VIF / GVIF).
# VIF < 5  → acceptable
# VIF > 10 → serious multicollinearity problem
#
# Note: VIF cannot be directly computed from coxph(), so an approximating
# linear model on the same predictors is used (standard practice).
#
# Report finding: "All adjusted GVIF values were below commonly accepted
# thresholds → no evidence of problematic collinearity."
library(car)

vif_model <- lm(
  Survival_Months ~
    T_Stage + N_Stage + Grade + Age +
    Race + Marital_Status +
    Regional_Node_Examined + Reginol_Node_Positive,
  data = df
)
vif_values <- vif(vif_model)
print(vif_values)


# ── 5.4.4  Assumption 4: Influential Observations / Outliers (S 5.4.1.4) ──────
# Large deviance residuals may indicate influential observations.
# Most observations should lie within approximately ±3.
#
# Report finding: "No extreme or systematic patterns were observed →
# adequate model fit and stability of estimates."
dev_resid <- residuals(cox_final, type = "deviance")

png("Deviance_Residuals_Plot.png", width = 2400, height = 1800, res = 300)
plot(dev_resid,
     ylab = "Deviance Residuals",
     xlab = "Observation Number",
     main = "Deviance Residual Plot")
abline(h = c(-3, 3), col = "red", lwd = 2, lty = 2)   # ±3 reference lines
dev.off()


# ── 5.5  Model Performance Summary (S 5.5 in Report) ──────────────────────────
# Concordance index (C-index): measures discriminatory ability of the model
#   C = 0.5 → no better than chance
#   C = 1.0 → perfect discrimination
#
# Report finding:
#   Reduced Cox model:   C = 0.744 (good discrimination, but PH violated)
#   Final Stratified Cox: C = 0.709 (slightly lower, but PH assumption satisfied)
#   → Stratified model preferred for valid and unbiased inference.
summary(cox_final)$concordance


# ── 5.6  Export Hazard Ratio Table (Table 5.4 / Table 4 in Report) ───────────
# Extracts HR, 1/HR, 95% CI, and p-value for all predictors in the final model.
hr_table <- as.data.frame(summary(cox_final)$conf.int)
hr_table$p_value <- summary(cox_final)$coefficients[, "Pr(>|z|)"]
names(hr_table)[1:4] <- c("HR", "1/HR", "Lower_95CI", "Upper_95CI")
hr_table <- round(hr_table, 4)

print(hr_table)
write.csv(hr_table, "Final_Stratified_Cox_HR_Table.csv")
write.csv(hr_table, "Table4_HazardRatios.csv")

