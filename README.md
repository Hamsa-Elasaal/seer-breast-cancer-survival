# Survival Analysis of SEER Breast Cancer

Which factors affect breast-cancer survival?

## The question

Which factors affect breast-cancer survival?

## The data

The public SEER breast-cancer registry extract. The data is **not included**; SEER requires registration.

## The method

Kaplan–Meier survival curves and log-rank tests in R, comparing stage, race, receptor status and grade.

## Main finding

Survival differs significantly by stage and receptor status; hazard ratios: TODO.

## Tools used

`R`, `survival`

## How to run / reproduce

No runnable code is included. After obtaining SEER access, run `Surv()`/`survfit()` and `survdiff()` from the R survival package for each grouping variable.

## Contents

- project-brief.pdf — a short visual summary of the project.
- README.md — this file.

## Notes

- No raw datasets, exam papers, lecture material, or third-party work are included in this repository.
- Where a dataset is public, the source is named above so you can download it yourself.
- Anything not verifiable from the project material is marked **TODO**.

---

Hamsa Hani Elassal · [github.com/Hamsa-Elasaal](https://github.com/Hamsa-Elasaal)
