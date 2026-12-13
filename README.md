# Simulated driving performance in recently concussed young drivers — analysis code

Analysis code for the manuscript *Simulated Driving Performance in Recently Concussed Young Drivers: A Longitudinal Study* (submitted to *Accident Analysis & Prevention*).

## Contents

| File | What it does |
|---|---|
| `TBI_study_2017_analysis.ipynb` | Main analysis (R kernel): negative binomial and Poisson models, mixed model, ANOVA/ANCOVA tables, robustness checks, event-based outcomes (acceleration, braking, time-to-collision), multiple-testing adjustment, and Figures 6–8 |
| `scripts/reviewer_analyses.R` | Sensitivity analyses: mixed-model contrasts, age-restricted samples, prior concussion, driving exposure, days since injury, ISO 17488 scoring, misses recounted from the trial-level file, scheduled VCS block times, exclusion of the participant with the lane-position artifact, testing within 14 days of injury, and multiplicity with the primary mixed-model *p*-value |
| `scripts/make_figures.R` | Figures 6–8 (miss count and VCS reaction time by visit; baseline miss-count distribution) |
| `scripts/make_fig2_trace.R` | Figure 2 (single-participant TDRT response-time trace) |
| `scripts/make_graphical_abstract.R` | Graphical abstract (design, mean misses by visit, key estimates); run with `Rscript scripts/make_graphical_abstract.R <path to simulation_Wide .dta>` |

Run the first two cells of the notebook first; the scripts use the objects `dat`, `num()` and `baseline.model` that they create.

## Samples

All 49 participants (19 concussed, 30 controls) are used for every baseline outcome except lane position (SDLP), where one participant with a lane-recording artifact is excluded (n = 48). At follow-up 47 participants returned: n = 47 for all outcomes except time-to-collision (n = 46, one participant without a valid value) and lane position (n = 46).

## Data

The study data are **not included**. They contain participant-level information collected under University of Washington IRB #51776 and cannot be shared publicly. De-identified summaries are available from the corresponding author on reasonable request, subject to an appropriate data sharing agreement.

The code expects two Stata files in the working directory (or `/content` on Google Colab):

- `simulation_Wide_061617_BaselineSurvey_2017-05-01_1110_combined.dta` — one row per participant
- `All_TDRT_Measures_061617_BaselineSurvey_2017-05-01_1110_combined.dta` — one row per TDRT stimulus (baseline)

## Software

R 4.6.2 with MASS 7.3, glmmTMB 1.1.15, readstata13 0.11, and heplots (Box's *M*).
