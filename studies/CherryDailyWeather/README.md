# Does the association survive a check against daily temperatures?

[English](README.md) · [简体中文](README.zh-CN.md) · [Index / 索引](../../README.md)

[First flowers](../CherryFirstBloom/README.md) · [Full bloom](../CherryFullBloom/README.md) · Daily temperatures

**The association remained in 634 station-years with seven daily observations.** Across 11 warm sites, a 1°C higher November–January mean was associated with a 20.62 percentage point lower estimated probability of full bloom within seven days and a 1.09-day longer interval.

## Hold the sample fixed

| Records | Temperature after first bloom | Estimated change in seven-day probability per 1°C warmer winter |
|---|---|---:|
| 767 station-years | Monthly interpolation | −22.73 percentage points |
| Same 634 station-years | Monthly interpolation | −24.21 percentage points |
| Same 634 station-years | Observed daily means | −20.62 percentage points |

Compare the last two rows to isolate the change in temperature measurement. The estimated difference is +3.59 percentage points, with a reported year-bootstrap 95% interval from −0.20 to +7.74. The interval crosses zero. The data cannot establish that interpolation consistently overstates the association.

The 133 omitted station-years include many older, cooler winters. In this subgroup, the separate JMA daily check gave a smaller estimated change of −7.50 percentage points. Date boundaries, station matching, missing daily means and differences between station and canopy temperatures can all affect the comparison. The daily weather data come from [NOAA’s GHCN-Daily archive](https://www.ncei.noaa.gov/pub/data/ghcn/daily/) and JMA. The flowering outcomes still come from the same JMA records.

[Model estimates](main_comparisons.tsv) · [Station matching](station_matching_and_coverage.tsv) · [Seven-day readings](data/daily_post7_windows_raw.tsv) · [Counterexamples](data/adverse_cases_and_counterexamples.tsv)

## Data and review

Gemini analyzed observations from the [Japan Meteorological Agency](https://www.data.jma.go.jp/sakura/data/). The [sources](sources.tsv) document the processed data. These three studies reuse observations. They provide no independent biological validation or causal test.

[Analysis plan](PLAN.md) · [Original analysis in Chinese](REPORT.md) · [Reported checks](SELF_CHECK.md) · [File hashes](SHA256SUMS)

The review above limits the interpretation of the original report. These were internal analysis plans. Private paths have been removed from the public copies. Changes to the daily study’s verifier limit the plan check to the public file and remove a lookup for a private summary. The archived tables and the Python analysis are supplied for inspection. Numerical results have not been independently recomputed.

Use Python 3 and the standard library in a copy of this folder. The analysis can rewrite generated tables.

```sh
shasum -a 256 -c SHA256SUMS
python3 scripts/analyze_b06.py
python3 scripts/verify_b06.py
```
