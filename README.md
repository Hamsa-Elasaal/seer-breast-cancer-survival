![Survival analysis of SEER breast cancer](seer-banner.png)

# Survival Analysis of SEER Breast Cancer

Which factors affect breast-cancer survival?

## The question

Which clinical and demographic factors are associated with survival in women with breast cancer, and how large is each factor's effect once the other factors are taken into account?

## The data

4,024 female breast-cancer patients from SEER, the Surveillance, Epidemiology and End Results programme of the US National Cancer Institute.

The extract is the **SEER Breast Cancer Data** set published on IEEE DataPort by Jing Teng (2019), DOI [10.21227/a9qy-ph35](https://doi.org/10.21227/a9qy-ph35). It comes from the November 2017 SEER submission and covers women with infiltrating duct and lobular carcinoma diagnosed between 2006 and 2010, after excluding patients with unknown tumor size or unknown node counts and those with less than one month of follow-up.

The CSV as distributed has 16 columns: 14 clinical and demographic variables, the `Status` column, and one empty trailing column left over from the export. Dropping the empty column and deriving the event indicator from `Status` leaves 15 variables:

| Variable | Type | Values |
| --- | --- | --- |
| `Age` | numeric | 30 to 69 years |
| `Race` | categorical | White, Black, Other |
| `Marital_Status` | categorical | Married, Single, Widowed, Div/Sep |
| `T_Stage` | categorical | T1 to T4 |
| `N_Stage` | categorical | N1 to N3 |
| `X6th_Stage` | categorical | IIA to IIIC |
| `Grade` | categorical | I to IV |
| `Anatomic_Stage` | categorical | Regional, Distant |
| `Tumor_Size` | numeric | 1 to 140 mm |
| `Estrogen_Status` | categorical | Positive, Negative |
| `Progesterone_Status` | categorical | Positive, Negative |
| `Regional_Node_Examined` | numeric | 1 to 61 |
| `Reginol_Node_Positive` | numeric | 1 to 46 (spelling as it appears in the file) |
| `Survival_Months` | numeric | follow-up time, 1 to 107 months |
| `Status` | categorical | Dead or Alive. The event indicator `Event` is derived from it: Dead = 1, Alive = 0 (censored) |

**The data is not included in this repository.** SEER data is released under a data use agreement, so it is not redistributed here. To get it yourself:

1. Open the SEER data access page, https://seer.cancer.gov/data/access.html, and start a request in the Data Request System. Choose the Research Data if you have no eRA Commons or HHS account; Research Plus requires one.
2. Acknowledge the SEER Research Data Use Agreement and the SEER Treatment Data Limitations, then submit the form. Requests are processed in about two business days and you receive a SEER*Stat account by email.
3. Install SEER*Stat (a Windows application) from https://seer.cancer.gov/seerstat/ and sign in with the same email address.

The IEEE DataPort copy cited above can also be downloaded as a CSV directly.

## The method

1. **Data cleaning.** Event indicator built from `Status`; categorical variables recoded and factored with clinically meaningful reference categories; a grouped `Age_Group` (30 to 40, 41 to 50, 51 to 60, 61 to 69) built for the stratified Kaplan-Meier plots. Zero missing values and zero duplicates across all variables, so no imputation was needed.
2. **Descriptives.** A baseline table by survival status, with a p-value for every variable.
3. **Kaplan-Meier.** Overall survival, then by anatomic stage, race, estrogen receptor status, progesterone receptor status and tumor grade, each with a risk table.
4. **Log-rank tests.** Anatomic stage, race, estrogen receptor status, progesterone receptor status, tumor grade, T stage and N stage.
5. **Cox proportional hazards.** A full model with every covariate, then a reduced model. The proportional hazards assumption was tested with Schoenfeld residuals (`cox.zph`). Estrogen and progesterone receptor status violated it, so the final model is a stratified Cox model with those two as strata. Linearity was checked with martingale residuals, collinearity with VIF, and influence with deviance residuals.

## Main finding

Survival is high overall and separates sharply by stage, grade and hormone receptor status.

- 616 of the 4,024 patients died, a mortality rate of 15.3%. Median survival was not reached: survival stayed well above 50% across the 107 months, at about 90% by month 50 and about 79% by month 100.
- At the end of follow-up, survival was about 79% for regional disease against 55% for distant disease, 81% for White patients against 69% for Black patients and 86% for the Other group. Estrogen receptor positive and progesterone receptor positive tumors both sat above their negative counterparts throughout.
- Every log-rank test was significant: estrogen receptor χ² = 172, progesterone receptor χ² = 134, N stage χ² = 299, tumor grade χ² = 112 and T stage χ² = 108 (all p < 2×10⁻¹⁶), anatomic stage χ² = 47.6 (df 1, p = 5×10⁻¹²) and race χ² = 31.0 (df 2, p = 2×10⁻⁷).
- In the final stratified Cox model (C-index 0.709), compared with T1 tumors, T4 tumors carried 2.44 times the hazard of death (95% CI 1.70 to 3.49); Grade IV carried 4.56 times the hazard of Grade I (2.18 to 9.56); N3 carried 1.83 times the hazard of N1 (1.29 to 2.59). Each year of age added 2.0% to the hazard (1.01 to 1.03). Black patients had 1.48 times the hazard of White patients (1.15 to 1.90), and patients in the Other group 0.69 times (0.49 to 0.99). Divorced or separated patients had 1.25 times the hazard of married patients (1.01 to 1.56); single and widowed patients did not differ significantly. Each additional examined node lowered the hazard (HR 0.97, 0.96 to 0.98) and each additional positive node raised it (HR 1.06, 1.04 to 1.09).
- The reduced Cox model reached a C-index of 0.744 but violated proportional hazards (global Schoenfeld p = 0.00025, driven by estrogen and progesterone receptor status). Stratifying on those two variables satisfied the assumption (global p = 0.98) at a small cost in discrimination.

The full written report, with the descriptive tables, every figure and the complete model output, is in this repository as `SEER-Report-noid.pdf` (18 pages).

## Tools used

`R`: survival, survminer, ggplot2, dplyr, janitor, tableone, car.

## How to run / reproduce

1. Get the dataset as described under **The data** and save the CSV next to the script as `SEER Breast Cancer Dataset.csv`. That is the filename the script reads, and the file itself is not in this repository.
2. Install the packages listed under **Tools used**.
3. Open `SEER-Analysis.R` and run it top to bottom. It prints the tables and writes them to the working directory: `Table1_Baseline.csv`, `Fig1_EventChart.png`, `Fig2_AgeDistribution.png`, `Fig3_TumorSize.png`, `Table2_LogRank_Results.csv`, `Final_Stratified_Cox_HR_Table.csv` and `Table4_HazardRatios.csv`.

## Contents

- `README.md`: this file.
- `SEER-Analysis.R`: the full analysis script, 805 lines.
- `project-brief.pdf`: a one-page summary of the project.
- `SEER-Report-noid.pdf`: the full project report, 18 pages.
- `seer-banner.png`: the banner above.

## Notes

- The dataset is not included, and the data use agreement applies to whoever downloads it. Do not commit the CSV to a repository.
- Every figure quoted above comes from the full report, included in this repository as `SEER-Report-noid.pdf`.

## Acknowledgements

This project was done by Habiba Aboalhassan Abdlhamid, Hamsa Hani Samir, Nouran Tarek Youssef, Sama Tamer Mohamed Mohamed Eissa and Salma Saeed Fathi Saeed, and supervised by Dr. Wafaa Ibrahim.

It was submitted for the Biostatistics course (S408) at Cairo University, Faculty of Economics and Political Science, Statistics Department, English Section, fourth academic year.

---

Hamsa Hani Elassal · [github.com/Hamsa-Elasaal](https://github.com/Hamsa-Elasaal)
