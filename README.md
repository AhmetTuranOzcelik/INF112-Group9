# Computational Screening of Green Tea Extract as a Potential Cosmetic Preservative

**INF112 – Python for Bioengineers | Group 9 | Fall 2026**

**Authors:** Hafsa Ömer, Feyza Nur Kuşkaya, Hayrünnisa Koç, Ahmet Turan Özçelik, Büşra Özcan.

## 1. Background and objective
Water-based cosmetics may be susceptible to microbial contamination. Hyaluronic acid (HA) moisturizers motivate this project, and green tea extract is considered a potential natural preservative. We focus on *Staphylococcus aureus* because of its relevance to skin and cosmetics. Our objective is to develop and evaluate a Python workflow for growth-rate analysis and IC50 estimation using synthetic OD600 data, not to demonstrate actual preservative efficacy.

## 2. Simulation design
Six positive doses (1.25, 2.5, 5, 10, 20 and 40 mg/mL) and an untreated control (0 mg/mL) are simulated with three replicates each. Measurements span 0–24 h at 0.5 h intervals: 49 time points, 21 wells and 1,029 readings per run.

| Synthetic parameter | Value |
|---|---:|
| Control growth rate | 0.8 h⁻¹ |
| Input IC50 | 10 mg/mL |
| Maximum log growth A | 3 |
| Lag parameter | 2 h |
| Reference OD0 | 0.05 |
| Gaussian measurement noise SD | 0.03 OD units |

These values are assumptions, not literature-derived measurements. The dose-dependent growth rate is μ(D) = μ0 / (1 + D / IC50). Ideal OD is OD0 × exp(y), where y follows the modified Gompertz model. Independent zero-mean Gaussian noise is added to each reading.

## 3. Methods
1. **NumPy:** generate synthetic readings and numerical summaries.
2. **SciPy:** fit the modified Gompertz model, y = A exp(−exp((μe/A)(λ−t)+1)), to ln(OD/OD0) without smoothing. Nonpositive noisy readings are excluded from the log fit but retained in the raw CSV. A well with late-minus-early mean OD below 0.09 is labeled `no growth` (an illustrative computational threshold, not MIC). Failed or no-growth fits have missing parameters; group means use successful fits only, and missing dose means prevent IC50 fitting. Growth-rate fit standard errors are obtained from the covariance matrix.
3. Calculate inhibition as 100 × (1 − μdose/μcontrol), using mean fitted rates. Fit the Hill equation I(D) = 100 / (1 + (IC50/D)^s) for positive doses, with fixed 0% and 100% limits. If all positive-dose inhibitions are below 50%, report IC50 > 40 mg/mL under the assumed monotonic response. Out-of-range fits are flagged. IC50 is a 50% growth-rate reduction, not MIC (lowest concentration preventing visible growth).
4. **Pandas:** export raw readings, well fits, dose summaries and validation errors to CSV.
5. **Matplotlib:** plot noisy readings and fitted growth curves, log-dose response and IC50, and mean growth rates ± SEM across replicates. SEM is sample SD divided by the square root of the number of successful fits.

## 4. Results
The example run (seed 42) estimates IC50 at **8.48 mg/mL**, versus the synthetic input of 10 mg/mL (approximately 15.2% absolute percentage error).

![Three-panel results](outputs/results.png)

## 5. Computational validation
Twenty additional runs (seeds 100–119) use the same input parameters and different random measurement noise. Absolute percentage error = |estimate − input| / input × 100. All 20 runs returned numerical IC50 estimates.

| Metric | Result |
|---|---:|
| Mean absolute IC50 percentage error | 21.6% |
| Range of dose-specific mean absolute growth-rate percentage errors | 6.7–10.4% |

![Validation](outputs/validation.png)

The workflow recovers parameters approximately, but accuracy needs improvement. No acceptance threshold was established. Because simulation and fitting use related models, this is a computational recovery test rather than independent biological validation.

## 6. Limitations and conclusion
- OD600 measures turbidity, not viable cells directly.
- Only one organism is represented; its actual response is not measured.
- HA viscosity, pH, extract optical interference and other formulation effects are not explicitly modeled. Gaussian noise represents measurement noise only.
- A fixed upper inhibition limit and shared growth capacity are modeling assumptions.
- Real experimental data and appropriate cosmetic antimicrobial protection evaluation (ISO 11930) are needed before drawing conclusions about product preservation or safety.

The project combines microbiology, mathematical modeling and Python to demonstrate a reproducible screening workflow, not a validated cosmetic formulation.

## 7. How to run
Use Python 3. Install dependencies and run from the repository directory:

```bash
python -m pip install -r requirements.txt
python main.py
```

The script regenerates the `outputs/` directory. It uses fixed random seeds for reproducibility. Minor numerical differences may occur across platforms.

## 8. Repository contents
- `main.py`: complete simulation, fitting, export, plotting and validation pipeline.
- `requirements.txt`: tested library versions (Python 3.11 or newer recommended; SciPy 1.17 requires Python 3.11+).
- `outputs/raw_data.csv`: 1,029 synthetic readings.
- `outputs/well_results.csv`: fitted parameters, standard errors and status for each well.
- `outputs/dose_summary.csv`: mean rates, SEM, counts and inhibition.
- `outputs/ic50.csv`: example IC50, slope, status, input IC50 and absolute percentage error.
- `outputs/validation.csv`: 20 runs and percentage errors.
- `outputs/validation_summary.csv`: average errors.
- `outputs/results.png`, `outputs/validation.png`: figures.

## 9. References
- Zwietering, M. H., Jongenburger, I., Rombouts, F. M., & Van't Riet, K. J. A. E. M. (1990). Modeling of the bacterial growth curve. Applied and environmental microbiology, 56(6), 1875-1881.
- Standard, I. S. O. (2012). 11930: 2012. Cosmetics—Microbiology—Evaluation of the Antimicrobial Protection of a Cosmetic Product. International Organization for Standardization (ISO): Geneva, Switzerland.
- Acosta, M., van Erp, M., Rudolph, S., Hartig, O., Spahiu, B., Rula, A., ... & Osborne, F. (Eds.). (2026). The Semantic Web: 23rd European Semantic Web Conference, ESWC 2026, Dubrovnik, Croatia, May 10–14, 2026, Proceedings, Part I. Springer Nature.

## Full project report
The final report is submitted separately as a PDF; complete the group details before submission.

## Data dictionary and verification

All CSV files are generated by `main.py`; no external experimental dataset is used. CSV files retain full numerical precision. Dose is in mg/mL, time and lag in hours, mu and fit_se in h⁻¹, inhibition and errors in percentage points or percent as indicated. `A` is dimensionless. `count` is the number of successful fits, and `sem` is the standard error across replicates, distinct from the within-fit `fit_se`. Negative noisy OD readings are retained in raw data but excluded from logarithmic fitting. Blank fit fields indicate missing estimates, not zero. Validation summary contains mean absolute percentage errors by metric.

The six original CSV files were compared against a fresh execution with the pinned dependencies; all matched within numerical tolerance. The example and validation results remain unchanged. The report draft requires group confirmation of student numbers, actual contributions and repository links before submission. ChatGPT assisted with code, documentation, visualization and report preparation.
