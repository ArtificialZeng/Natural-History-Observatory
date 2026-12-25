# Do warm winters delay the first cherry blossoms?

[English](README.md) · [简体中文](README.zh-CN.md) · [Index / 索引](../../README.md)

First flowers · [Full bloom](../CherryFullBloom/README.md) · [Daily temperatures](../CherryDailyWeather/README.md)

**In the warmer region, first flowering averaged 2.09 days later after a warmer winter.** The comparison pairs years at the same station with similar February temperatures. Years can enter more than one pair, and Fukuoka showed the opposite direction.

The source archive spans 16 Japanese weather stations from 1953 to 2025. Winter here covers November through January. February temperature is an incomplete description of spring conditions. In particular, March weather can offset an earlier delay.

## Did winter temperature improve predictions?

| Metric in four held-out warm sites, 2016–25 | Without winter temperature | With winter temperature |
|---|---:|---:|
| Root mean squared error, days | 5.85 | 5.72 |
| Mean absolute error, days | 5.01 | 4.97 |
| Mean signed error, days | −0.79 | −1.91 |

The first two errors fell slightly, while the mean error moved further from zero. The test uses held-out records from the same observation system. At cold sites, the interval for the slope includes zero, which leaves its direction uncertain. Evidence for the separate station-specific predictions is incomplete.

**Editorial correction.** The archived report treats a 2024 full-bloom date for Kagoshima as missing. The follow-up found an entry in the final JMA table. This issue concerns full bloom. The next study omits that station and that year in its main comparison. The winter association already has precedents.

[Pair and prediction results](key_comparisons.tsv) · [Station summary](station_summary.tsv) · [Model output](data/model_results_summary.json)

## Data and review

Gemini analyzed observations from the [Japan Meteorological Agency](https://www.data.jma.go.jp/sakura/data/). The [sources](sources.tsv) document the processed data. These three studies reuse observations. They provide no independent biological validation or causal test.

[Analysis plan](PLAN.md) · [Original analysis in Chinese](REPORT.md) · [Reported checks](SELF_CHECK.md) · [File hashes](SHA256SUMS)

The review above limits the interpretation of the original report. These were internal analysis plans. Private paths have been removed from the public copies. Changes to the daily study’s verifier limit the plan check to the public file and remove a lookup for a private summary. The archived tables and the Python analysis are supplied for inspection. Numerical results have not been independently recomputed.

Use Python 3 and the standard library in a copy of this folder. The analysis can rewrite generated tables.

```sh
shasum -a 256 -c SHA256SUMS
python3 scripts/analyze_b04.py
python3 scripts/verify_b04.py
```
