# Consistency filtering and mileage drift in Texas crash data

Code and derived tables for the paper *When highway mileage moves but the road does not: how consistency filtering can erase high-risk highways from safety screening*.

Highway crashes are often joined to roadway files by mileage. In Texas, recorded mileage changed on a quarter of the state system between 2018 and 2024, although the roads rarely moved. Deleting the crash records that disagree with an older roadway file removes most crashes on several Interstates. This repository holds a small tool that looks for the problem in any crash and roadway files, and the code behind the paper.

## Check your own files

    pip install -r requirements.txt
    python tool/check_mileage_tool.py          # self-test, a few seconds

    python tool/mileage_check.py --crashes crashes.csv --crash-cols route mile lon lat \
        --roads 2020=roads2020.shp 2024=roads2024.gpkg --road-cols route begin end --out report

The tool reports which roadway edition the crash mileage follows, which routes are offset, and what share of each highway class a filter would delete. Mileage must be in miles, and route names must be written the same way in every file. Add `--projection EPSG:3081` to test whether mileage was measured on a map projection. `tool/example_report_texas.txt` shows a real report.

The tool has been tested on Texas data and on a made-up example, with Python 3.13, numpy 2.5, pandas 3.0, shapely 2.2, pyproj 3.8, geopandas 1.2 and xgboost 3.5. It compares files. It does not show whether a crash location is correct.

## Contents

| Folder | Contents |
| --- | --- |
| `tool` | The diagnostic script, its self-test and an example report |
| `code` | Scripts for the paper |
| `data` | Derived tables behind every figure and table, described in `data/README.md` |
| `figures` | Figures 1 to 5 and S1 |
| `docs` | How to obtain the crash and roadway data |

## Repeat the paper

**From the tables in this repository** (about a minute):

    python code/summarize.py data/statewide_screening_runs.csv.gz data/sensitivity_runs.csv.gz data
    python code/make_figures.py data figures

**From the raw data** (about 40 minutes on two processors). First follow `docs/get_the_data.md`, and put all raw files in one folder, here called `raw`.

    python code/download_roads.py raw 2018 2020 2021 2024
    python code/drift_and_formula.py raw data
    python code/prepare_statewide.py raw input.pkl data
    python code/run_statewide_screening.py input.pkl data/statewide_screening_runs.csv.gz
    python code/run_sensitivity.py input.pkl data/sensitivity_runs.csv.gz
    python code/run_pooled_screening.py input.pkl data/pooled_screening_runs.csv
    python code/summarize.py data/statewide_screening_runs.csv.gz data/sensitivity_runs.csv.gz data
    python code/make_figures.py data figures

TxDOT revises both data sources, so a later download can give slightly different numbers.

## What is not included

- **Crash records.** Individual records must come from TxDOT's public query tool.
- **Roadway files.** TxDOT's terms for several editions do not allow them to be passed on without written consent. The download script fetches your own copy.
- **Code for five tables.** The comparison of all 14 inventories, the grid behind the Figure 1 map, the fatal crash exposure and the west Houston check were run in a web browser. Their results are in `data`. Python repeated the 2018, 2020 and 2021 comparisons and agreed to within 2 miles in 73,000.

## Licenses

Code: MIT (`LICENSE`). Derived tables and figures: CC BY 4.0 (`LICENSE-DATA.md`). TxDOT holds the rights to the source data.

## Citation

Ray, M. (2026). *Consistency filtering and mileage drift in Texas crash data: code and derived tables* (version 1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25824121

See also `CITATION.cff`, or use the "Cite this repository" button on GitHub.

## Disclaimer

The analyses and conclusions are the authors' own and do not represent TxDOT or the State of Texas. TxDOT makes no warranty as to the accuracy, completeness or timeliness of its data. Anthropic Claude was used to write and run this code. The authors are responsible for checking it.
