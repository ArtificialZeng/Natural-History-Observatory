# Once the flowers open, how long until full bloom?

[English](README.md) · [简体中文](README.zh-CN.md) · [Index / 索引](../../README.md)

[First flowers](../CherryFirstBloom/README.md) · Full bloom · [Daily temperatures](../CherryDailyWeather/README.md)

**A warmer winter was associated with a longer wait from first flowering to full bloom.** In 767 station-years at 11 warm sites, a 1°C increase in the November–January average corresponded to a 22.73 percentage point lower estimated probability of full bloom within seven days and an interval about 1.37 days longer.

The analysis starts with 24 stations. The main comparison excludes Kagoshima, all of 2024 and incomplete flowering records. Each station-year represents one station observed in one year. The model adjusts for station, first flowering date and estimated temperature in the next seven days. The result is a conditional association.

## A limitation worth testing

The seven-day temperatures came mainly from interpolating monthly means. A small temperature audit found a mean absolute error of 1.28°C, larger than the 0.5°C tolerance used for matching. Two apparently similar weeks may have had quite different weather. That motivated the daily-temperature follow-up.

In a recent holdout from eight warm sites, the reported root mean squared error for the interval went from 2.536 to 2.002 days. Gains varied across groups, and the same archive supplies all flowering dates. Coding all missing outcomes as successes did not reverse the direction. The reasons for missing records remain unresolved.

[Key comparisons](key_comparisons.tsv) · [Station-years](station_year_phenology_and_weather.tsv) · [Temperature audit](data/jma_highres_temp_audit.tsv) · [Station and species checks](data/jma_station_species_and_termination_audit.tsv)

## Data and review

Gemini analyzed observations from the [Japan Meteorological Agency](https://www.data.jma.go.jp/sakura/data/). The [sources](sources.tsv) document the processed data. These three studies reuse observations. They provide no independent biological validation or causal test.

[Analysis plan](PLAN.md) · [Original analysis in Chinese](REPORT.md) · [Reported checks](SELF_CHECK.md) · [File hashes](SHA256SUMS)

The review above limits the interpretation of the original report. These were internal analysis plans. Private paths have been removed from the public copies. Changes to the daily study’s verifier limit the plan check to the public file and remove a lookup for a private summary. The archived tables and the Python analysis are supplied for inspection. Numerical results have not been independently recomputed.

Use Python 3 and the standard library in a copy of this folder. The analysis can rewrite generated tables.

```sh
shasum -a 256 -c SHA256SUMS
python3 scripts/analyze_b05.py
python3 scripts/verify_b05.py
```
