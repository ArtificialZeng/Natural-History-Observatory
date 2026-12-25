# 樱花开了，离盛花还有几天？

[English](README.md) · [简体中文](README.zh-CN.md) · [Index / 索引](../../README.zh-CN.md)

[始花](../CherryFirstBloom/README.zh-CN.md) · 盛花 · [日均温](../CherryDailyWeather/README.zh-CN.md)

**冬季较暖时，从始花到盛花的等待时间也较长。** 在暖区 11 站的 767 个站年中，上年十一月至当年一月均温每高 1°C，七天内到达盛花的估计概率低 22.73 个百分点，间隔约长 1.37 天。

起始资料覆盖 24 站。主分析排除鹿儿岛、整个 2024 年以及花期记录不完整的站年。一个站年指一个站点在一个年份的记录。模型控制站点、始花日期和始花后七天的估计气温，结果属于条件关联。

## 为什么还要检查日温？

花后七天的气温主要来自月均温插值。小样本核查报告的平均绝对误差为 1.28°C，高于配对时允许的 0.5°C。两周的插值气温相近，实测天气仍可能不同。下一项研究据此改用了实测日温。

在暖区八站的近期留出样本中，预测间隔的均方根误差由 2.536 天降至 2.002 天。不同组的改善幅度不一，花期记录仍来自同一档案。把缺报全部计为按期盛花，关联方向仍相同，缺报原因尚未确定。

[主要对照](key_comparisons.tsv) · [站年表](station_year_phenology_and_weather.tsv) · [温度抽查](data/jma_highres_temp_audit.tsv) · [站点与品种核查](data/jma_station_species_and_termination_audit.tsv)

## 数据与审阅

Gemini 分析了[日本气象厅](https://www.data.jma.go.jp/sakura/data/)的观测资料。[来源表](sources.tsv)列出加工数据的出处。三项研究共用部分观测，缺少独立的生物学验证，不能推断因果。

[分析计划](PLAN.md) · [中文原报告](REPORT.md) · [自检记录](SELF_CHECK.md) · [文件校验值](SHA256SUMS)

原报告的结论按本页审阅说明限定。计划为项目内部文件，公开副本已移除私人路径。日温研究的校验脚本改为核对公开版计划，并移除了对私人摘要的查找。随附归档表格与 Python 分析代码，未独立复算数值。

使用 Python 3 标准库，在本目录的副本中运行。分析脚本可能改写生成的表格。

```sh
shasum -a 256 -c SHA256SUMS
python3 scripts/analyze_b05.py
python3 scripts/verify_b05.py
```
