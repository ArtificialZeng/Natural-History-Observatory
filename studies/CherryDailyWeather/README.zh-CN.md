# 换成实测日温，暖冬和盛花推迟的关联还在吗？

[English](README.md) · [简体中文](README.zh-CN.md) · [Index / 索引](../../README.zh-CN.md)

[始花](../CherryFirstBloom/README.zh-CN.md) · [盛花](../CherryFullBloom/README.zh-CN.md) · 日均温

**在连续七天均有日温记录的 634 个站年中，仍能看到这一关联。** 在暖区 11 个站点，上年十一月至当年一月均温每高 1°C，七天内盛花的估计概率低 20.62 个百分点，间隔约长 1.09 天。

## 先固定样本，再比较温度测法

| 记录 | 始花后的气温 | 冬温每高 1°C，七天内盛花的估计概率变化 |
|---|---|---:|
| 767 个站年 | 月均温插值 | −22.73 个百分点 |
| 同一批 634 个站年 | 月均温插值 | −24.21 个百分点 |
| 同一批 634 个站年 | 实测日均温 | −20.62 个百分点 |

比较后两行才能分开测温方式和样本变化。估计差为 +3.59 个百分点，按年重抽样得到的 95% 区间为 −0.20 至 +7.74 个百分点。区间跨零，无法认定插值系统性高估了关联。

缺失的 133 个站年中，较早年份和较冷冬季较多。这批记录另用日本气象厅日均温检查，估计变化较小，为 −7.50 个百分点。日期分界、台站匹配、日均温缺测，以及气象站和树冠的温差都可能影响比较。天气资料来自 [NOAA 的 GHCN-Daily 档案](https://www.ncei.noaa.gov/pub/data/ghcn/daily/)和日本气象厅。花期结局仍来自同一批气象厅记录。

[模型估计](main_comparisons.tsv) · [站点匹配](station_matching_and_coverage.tsv) · [逐日读数](data/daily_post7_windows_raw.tsv) · [反例](data/adverse_cases_and_counterexamples.tsv)

## 数据与审阅

Gemini 分析了[日本气象厅](https://www.data.jma.go.jp/sakura/data/)的观测资料。[来源表](sources.tsv)列出加工数据的出处。三项研究共用部分观测，缺少独立的生物学验证，不能推断因果。

[分析计划](PLAN.md) · [中文原报告](REPORT.md) · [自检记录](SELF_CHECK.md) · [文件校验值](SHA256SUMS)

原报告的结论按本页审阅说明限定。计划为项目内部文件，公开副本已移除私人路径。日温研究的校验脚本改为核对公开版计划，并移除了对私人摘要的查找。随附归档表格与 Python 分析代码，未独立复算数值。

使用 Python 3 标准库，在本目录的副本中运行。分析脚本可能改写生成的表格。

```sh
shasum -a 256 -c SHA256SUMS
python3 scripts/analyze_b06.py
python3 scripts/verify_b06.py
```
