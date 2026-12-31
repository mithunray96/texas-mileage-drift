# Derived tables

DFO is distance from origin, the mileage recorded along a route. "Shifted" means that DFO differs by more than the stated distance at the same place. No table contains individual crash records.

| File | Paper | Contents |
| --- | --- | --- |
| `drift_to_2024.csv` | Table 1, Fig. 1b | Miles shifted by more than each threshold, each inventory against 2024 * |
| `drift_consecutive.csv` | Section 4.1 | The same for consecutive inventories * |
| `map_grid_share_2018_2024.csv` | Fig. 1a | Share of 0.1-mile segments shifted in 0.16 degree cells, 69 rows from north to south and 84 columns from west to east. The top left corner is 106.7 W, 36.74 N * |
| `length_basis.csv` | Fig. 2c | Percent of testable mileage on ground (geodesic), projected (planar) or neither length, and percent on ground length by highway system * |
| `length_ratio_by_latitude.csv` | Fig. 2a, b | Recorded length minus ground length, percent, by half degree of latitude * |
| `drift_python_check.csv` | Section 3.7 | Python repeat of the drift and length-basis results |
| `formula_test.csv` | Fig. 3c, Table S3 | Shifted mileage that Equation (1) corrects |
| `formula_profiles.csv` | Fig. 3a, b | Observed and predicted shift along I-45 and I-30 |
| `houston_dating.csv` | Fig. 4a | Crashes located, and off by more than 0.03 mile, by inventory * |
| `statewide_dating.csv` | Fig. 4b | The same for statewide severe crashes, by crash year |
| `districts.csv` | Fig. S1 | Miles and fatal crashes affected in each district * |
| `fars_exposure.csv` | Section 4.5 | Statewide fatal crashes in a different 0.1-mile segment (`window`) * |
| `district_exposure.csv` | Table S2 | Severe crashes in a different segment, and records failing the check, by district |
| `statewide_screening_runs.csv.gz` | | Every run: district, grid origin (thousandths of a mile), test year, treatment, model |
| `statewide_screening_change.csv` | Table 3, Fig. 5a | Totals, percent change and 95% intervals (`hwy_`: highways resampled; `district_`: districts resampled) |
| `district_screening.csv` | Table S2, Fig. 5b | Percent change by district |
| `pooled_screening_runs.csv` | Section 4.6 | One statewide model and list |
| `sensitivity_runs.csv.gz` | | Every sensitivity run |
| `sensitivity.csv` | Tables 4, S1 | Percent change and 95% intervals by segment length, tolerance and budget |

\* Computed in a web browser. The code is not in this repository.

Treatments: `Matched` keeps every record in place. `Relocated` moves each record by the shift between inventories. `Filtered` deletes records shifted by more than the tolerance. `Random` deletes the same number at random.
Models: `AADT` traffic volume, `History` crash frequency, `NB` negative binomial, `EB` empirical Bayes, `XGB` XGBoost, `XGB_EB` XGBoost with an empirical Bayes update.
`by_hwy` lists the severe crashes captured on each highway in the test year.
