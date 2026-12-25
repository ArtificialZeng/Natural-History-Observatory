# AI_Biology B06 预注册研究与判别方案（盲态锁定稿）

**锁定时间与盲态声明**：本方案在检索、下载或读取任何新的逐日实测气温观测（NOAA NCEI GHCN-Daily 或新增日本气象厅逐日页面）之前撰写并一次性锁定。锁定后绝不事后修改任何假设、样本口径、温度定义、容差阈值或判别准则。所有本地文件读写严格限制在 `.` 目录内，不重跑 B05 旧程序，不访问外部目录、隐私账户或非公开来源。

---

## 一、单一核心科学问题（Single Primary Question）

在日本气象厅（JMA）同站纯染井吉野樱（*Cerasus × yedoensis* 'Somei-yoshino'）公开物候记录中，锁定 B05 的核心主检验口径：
- **核心区域与排除集**：暖区剔除已知文献先例站 `鹿児島`（WMO `47827`）与已知异常年 `2024`（`Warm Ex-Kagoshima & Ex-2024`，共 11 个现行观测暖站：`高知 47893`、`福岡 47807`、`静岡 47656`、`宮崎 47830`、`熊本 47819`、`長崎 47817`、`松山 47887`、`大分 47815`、`和歌山 47777`、`広島 47765`、`高松 47891`；B05 完整观测站年基线 $N_{\text{B05}} = 767$，另含 `6` 个已开花但盛花缺失未确认站年）；
- **固定前冬温度与结局定义**：前一年 11 月至当年 1 月均温 $T_{\text{NDJ}} = (T_{\text{Nov},y-1} + T_{\text{Dec},y-1} + T_{\text{Jan},y})/3$；始花后连续 7 个完整日历日窗口 $[d_0, d_0+6]$（其中 $d_0$ 为始花日 DOY，即花后第 0 至第 6 天共 7 天）；七天内达盛花指标 $A_7 = \mathbb{I}(D_{\text{full}} - D_{\text{open}} \le 7)$ 及花期推进间隔 $\Delta D = D_{\text{full}} - D_{\text{open}}$；
- **固定条件变量**：控制站点固定效应 $\alpha_i$ 与始花日历位置 $d_0$（`open_doy`）。

**唯一核心问题**：当把 B05 依赖月均温中点插值的花后 7 日温度代理 $T_{\text{post7}}^{\text{(spline)}}$，替换为公开气象站可溯源的 **`d0` 至 `d0+6` 连续 7 个完整实测日均温均值** $T_{\text{post7}}^{\text{(daily\_tavg)}}$，并**严格在同一完整有效样本 $\mathcal{S}_{\text{daily}}$ 上**比较两列控制模型时，B05 所报告的暖区条件冬温关联（基线 $N=767$ 上 $A_7$ 对 $T_{\text{NDJ}}$ 斜率 $\hat{\beta}_{\text{B05}}^{(A_7)} = -0.2273\text{ / }^\circ\text{C}$，$\Delta D$ 对 $T_{\text{NDJ}}$ 斜率 $\hat{\beta}_{\text{B05}}^{(\Delta D)} = +1.3657\text{ d / }^\circ\text{C}$）究竟能保留多少？

---

## 二、竞争解释与预设判别条件（Competing Explanations & Quantitative Criteria）

围绕“控制真实 7 日实测天气后，暖区前冬偏暖与花后 7 日达盛花率降低（花期拉长）的条件关联能否存留”，预先锁定以下四类互斥解释及定量判别规则：

### 1. 竞争解释定义
- **解释 `M0`（月插值伪影 / 短波花冷混淆主导）**：
  - 机制：暖冬与始花日期变化后，花后 7 天窗口 $[d_0, d_0+6]$ 经常遭遇月均温平滑无法捕捉的天气尺度倒春寒（“花冷え”，如 3 月下旬骤暖促发始花后紧接 3 月末—4 月初寒潮降温）。月插值温度 $T_{\text{post7}}^{\text{(spline)}}$ 系统性高估（或有偏平滑）了暖冬年份花后 7 天的真实实测日温，从而制造出“看似花后同温、实则花后更冷”的虚假负向冬温残差关联；一旦在同一完整样本上改用真实连续 7 日实测日均温 $T_{\text{post7}}^{\text{(daily\_tavg)}}$ 控制（或在真日温 $|\Delta T_{\text{post7}}^{\text{(daily\_tavg)}}| \le 0.5^\circ\text{C}$ 内重新配对），前冬温度 $T_{\text{NDJ}}$ 的条件关联大幅坍缩、与零统计相容甚至发生方向反转。
- **解释 `M1`（真实逐日同温下仍稳健保留的冬季残留关联）**：
  - 机制：月插值与真实 7 日日均温之间虽存在显著高频天气波动（$\text{MAE} > 1^\circ\text{C}$），但该天气尺度误差主要表现为花后短波噪声或仅造成温和稀释；在同一完整样本 $\mathcal{S}_{\text{daily}}$ 上控制真实连续 7 日实测日均温 $T_{\text{post7}}^{\text{(daily\_tavg)}}$ 与始花日 $d_0$ 后，暖区前冬偏暖仍实质性降低 7 天内达盛花概率（$\beta_{\text{daily}}^{(A_7)} < 0$）并拉长始花—盛花间隔（$\beta_{\text{daily}}^{(\Delta D)} > 0$），在真实日温容差 $|\Delta T_{\text{post7}}^{\text{(daily\_tavg)}}| \le 0.5^\circ\text{C}$ 配对下依然成立，而在冬温充裕的冷区对照站（10 站，`Cold Ex-2024`）中显著减弱或消失。
- **解释 `M_partial`（混合机制：短时天气混淆解释一部分，但真实日温控制后仍保留中等幅度关联）**：
  - 机制：月插值确实遗漏了部分与暖冬/早开耦合的短波花冷降温，使真实日温控制后的冬温条件斜率较同样本月插值斜率明显衰减，但衰减后核心关联方向未变、双聚类与整年分块自助法 95% 置信区间仍排斥零，保留率落在中等区间。
- **解释 `M_insuff`（公开有效逐日样本覆盖不足 / 统计证据不足）**：
  - 机制：若公开免登录逐日实测直接日均温在暖区有效完整 7 日站年数过少或年代/站点严重偏斜，导致真实日温控制下 $\beta_{\text{daily}}^{(A_7)}$ 的双聚类/整年分块 95% 置信区间既包含 `0` 又包含同样本月插值效应的 `50%` 以上（宽度过大无法区分伪影与真实效应），必须据实判定为**证据不足**，绝不退回月插值重申 B05 结论。

### 2. 定量保留率与判别阈值（锁定于主样本 $\mathcal{S}_{\text{daily}}$）
在同一完整实测日均温样本 $\mathcal{S}_{\text{daily}}$（满足 `Warm Ex-Kagoshima & Ex-2024`、`status_code == OBSERVED_BOTH` 且 `d0..d0+6` 连续 7 日均具备无质控缺陷的实测直接日均温 `TAVG`）上，拟合两个完全同构的固定效应条件线性概率模型（LPM）与间隔回归模型：

1. **同样本月插值基准列**：
   $$Y_{iy} = \alpha_i + \beta_{\text{spline|S}} T_{\text{NDJ},iy} + \gamma_{\text{spline}} T_{\text{post7},iy}^{\text{(spline)}} + \delta_{\text{spline}} d_{0,iy} + \varepsilon_{iy}$$
2. **同样本真实 7 日实测日均温主检验列**：
   $$Y_{iy} = \alpha_i + \beta_{\text{daily|S}} T_{\text{NDJ},iy} + \gamma_{\text{daily}} T_{\text{post7},iy}^{\text{(daily\_tavg)}} + \delta_{\text{daily}} d_{0,iy} + u_{iy}$$

其中主结局 $Y_{iy} = A_{7,iy} \in \{0,1\}$，协同连续结局 $Y_{iy} = \Delta D_{iy}$（天）。定义**同样本关联保留率（Same-Sample Retention Ratio）**：
$$R_{A_7} = \frac{\hat{\beta}_{\text{daily|S}}^{(A_7)}}{\hat{\beta}_{\text{spline|S}}^{(A_7)}}, \qquad R_{\Delta D} = \frac{\hat{\beta}_{\text{daily|S}}^{(\Delta D)}}{\hat{\beta}_{\text{spline|S}}^{(\Delta D)}}$$

**预设裁决准则（须同时对照站点+年份双聚类标准误与 5,000 次整年分块自助法 95% CI）**：
1. **判定支持 `M1`（稳健保留）**，当且仅当以下四项全部满足：
   - **方向与显著性**：主结局 $\hat{\beta}_{\text{daily|S}}^{(A_7)} < 0$ 且双聚类 95% CI 与整年分块自助法 95% CI 上界均 $< 0$（同时 $\hat{\beta}_{\text{daily|S}}^{(\Delta D)} > 0$ 且两类 95% CI 下界均 $> 0$）；
   - **保留幅度**：$R_{A_7} \ge 0.70$ 且 $R_{\Delta D} \ge 0.70$；
   - **真日温同温配对复核**：在同站真实日均温容差 $|\Delta T_{\text{post7}}^{\text{(daily\_tavg)}}| \le 0.5^\circ\text{C}$（且 $|\Delta d_0| \le 5\text{ d}$，$|\Delta T_{\text{NDJ}}| \ge 1.0^\circ\text{C}$）重匹配对中，暖冬侧减冷冬侧的平均 $\overline{\Delta A_7} < 0$、$\overline{\Delta(\Delta D)} > 0$；
   - **冷区对照可分**：在同一口径冷区完整日温样本（10 个冷站，`Cold Ex-2024`）上，$|\hat{\beta}_{\text{cold,daily}}^{(A_7)}| < 0.5 |\hat{\beta}_{\text{warm,daily}}^{(A_7)}|$，且暖冷斜率差 $\hat{\beta}_{\text{warm,daily}}^{(A_7)} - \hat{\beta}_{\text{cold,daily}}^{(A_7)} < 0$（整年分块 95% CI 不含 0）。
2. **判定支持 `M_partial`（部分保留 / 部分短波天气混淆）**：
   - 主结局 $\hat{\beta}_{\text{daily|S}}^{(A_7)} < 0$ 且双聚类与整年分块 95% CI 均不含 0，但保留率落在 $0.50 \le R_{A_7} < 0.70$（或 $0.50 \le R_{\Delta D} < 0.70$），或额外控制窗口内短时寒潮指标后进一步衰减但仍显著不为零。
3. **判定支持 `M0`（月插值伪影 / 花冷混淆主导）**：
   - 在样本功效充足（$N_{\mathcal{S}_{\text{daily}}} \ge 250$ 或 `95% CI` 半宽 $< 0.10\text{ / }^\circ\text{C}$）的前提下，出现：
     (a) **方向反转**（$\hat{\beta}_{\text{daily|S}}^{(A_7)} > 0$ 或 $\hat{\beta}_{\text{daily|S}}^{(\Delta D)} < 0$）；或
     (b) **与零统计相容**（双聚类或整年分块 95% CI 跨越 `0`）；或
     (c) **实质坍缩**（同样本保留率 $R_{A_7} < 0.50$）。
4. **判定为 `M_insuff`（证据不足）**：
   - 若可用完整直接日均温样本 $N_{\mathcal{S}_{\text{daily}}} < 250$ 且 $\hat{\beta}_{\text{daily|S}}^{(A_7)}$ 的 95% CI 同时包含 `0` 与 $0.5 \hat{\beta}_{\text{spline|S}}^{(A_7)}$，据实报告有效连续日温段与站年缺口，定为证据不足，禁止回退月插值维持原结论。

---

## 三、数据获取优先级、分阶段核验与严格术语/溯源边界

### 1. 第一优先级广覆盖逐日实测来源与两阶段策略
- **第一优先级来源**：
  1. **NOAA NCEI GHCN-Daily（Global Historical Climatology Network - Daily）** 公开免登录站点全记录（按站点 `.csv` 或 `.dly` 年度/全历史文件）及配套官方站点元数据表（`ghcnd-stations.txt`、`ghcnd-inventory.txt`、格式说明文档）；日本 WMO 地面基本站对应编码规则为 `JA0000` + 5 位 WMO 区站号（如 `JA000047656` 对应 `静岡 47656`）。
  2. **日本气象厅（JMA）正式公开逐日历史气象观测页**（`daily_s1.php` 日平均气温 `日平均気温`、日最高气温、日最低气温），用于：(a) 与 NOAA GHCN-Daily 重叠站年逐日交叉核验；(b) 若个别站点或近年（如 2025 年春季）在 GHCN-Daily 存在更新时滞或缺口，在严格核对同站编码、位置、观测日界与单位一致的前提下做来源分层审计（并在主表同时报告“纯单一来源同构样本”与“经交叉核验一致的合并实测样本”，显式检验来源异质性）。
- **强制两阶段核验流程（Pilot First, Then Expand）**：
  - **第一阶段（首批试点核验入表）**：先选取代表性试点站（含 `input/jma_highres_temp_audit.tsv` 已有 JMA 官方逐日真值的 `静岡 47656`、`鹿児島 47827` 以及暖区核心站 `福岡 47807`），核对站点表中的站码、经纬度、海拔、是否存在同名异站或迁站、时间口径（日本标准时 JST 日界 vs UTC 换算）、原始单位（GHCN-Daily `.dly` 为 `0.1°C` 整数，或 `daily-summaries` CSV 单位核查）、质量标记（`QFLAG` 非空一律剔除作缺测；核查 `MFLAG` 与 `SFLAG`）以及 `TAVG` 与 JMA `daily_s1.php` 逐日日均温的逐日差值。**必须先把首批试点站真实日值、交叉核验差值及获取状态写入试点核验表，确认无误后再扩展到全部 24 个纯染井吉野樱站。**
  - **第二阶段（扩展至全部 24 站）**：扩展到 11 个核心暖站（`Ex-Kagoshima`）、10 个冷区对照站，以及 3 个辅助暖站（`鹿児島 47827`、`種子島 47837`、`八丈島 47678`），构建完整站年流失瀑布表与花后 7 日逐日实测明细库。

### 2. 严格定义与证据性质边界（不可逾越）
1. **严禁混淆非实测日均数据**：绝不将逐月插值（`T_post7_spline` / `T_post7_cal`）、格点再分析（如 ERA5、JRA-55）、模式估算、逐旬记录（`10daily_s1.php`）或月/旬摘要称为“实测日均温”。
2. **直接日平均（`TAVG`）与最高最低温中点（`(TMAX+TMIN)/2`）物理隔离**：
   - 主检验列 $T_{\text{post7}}^{\text{(daily\_tavg)}}$ **仅允许使用**连续 7 天（`d0..d0+6`）全部具备无质控异常标记的**直接日平均气温**（GHCN-Daily `TAVG` 或 JMA 官方 24 时次/正点统计 `日平均気温`）；只要 7 天中有任意 1 天缺少直接 `TAVG`，该站年**不得**进入 `TAVG` 主样本 $\mathcal{S}_{\text{daily}}$（绝不用单日 `TMAX/TMIN` 中点或线性插补填补缺日！）。
   - 若站点具备连续 7 天完整实测日最高温 `TMAX` 与日最低温 `TMIN`，单独计算 7 日二极值中点均值 $T_{\text{post7}}^{\text{(daily\_mid)}} = \frac{1}{7}\sum_{k=0}^{6}\frac{T_{\max,d_0+k}+T_{\min,d_0+k}}{2}$，**仅作为独立敏感性列**列于主对照表与站年对比表中，绝不与直接日均温混合！
3. **气象分辨率改进 vs. 独立物候验证边界**：
   - 由于 NOAA GHCN-Daily 的 `JA000047xxx` 记录系国际交换（GTS / CLIMAT / SYNOP）转录自日本气象厅同一批 WMO 地面台站（`47xxx`），且物候（始花日、盛花日）仍来自 JMA 同一套生物季节观测档案，本项升级必须明确界定为**“同站气象时间分辨率改进（从月均插值升级为逐日实测）”**，**不属于独立物候观测计划验证**。
   - 独立性拆分必须按：(a) B05 预留空间批次（`Discovery` 3 站 vs `SpatialHoldoutA` 4 站 vs `NewHoldoutB` 4 站）；(b) 年代前后分段（如 `1953–1989` vs `1990–2023 & 2025`，及 GHCN `TAVG` 高覆盖年代段 vs 早期年代段）；以及 (c) 明确指出跨观测项目（如民间市民物候网络或独立植物园个体树逐日记录）在公开免登录长序列同站配对上的边界与缺口。

---

## 四、统计分解、同温配对容差复核、短时冷暖异常与不确定性设计

### 1. 全站年流失瀑布与三方严密分解（Three-Way Exact Decomposition）
从 `input/station_year_phenology_and_weather.tsv` 全量 `1,752` 站年（24 站 $\times$ 73 年）出发，逐级列出流失瀑布：
- 物候状态流失（`TERMINATED_POST_REFORM`、`NO_OPEN_ACTIVE_OR_PRESTART`、`OPENED_MISSING_FULL_UNCONFIRMED`）；
- 预设排除集（`鹿児島` 73 年、`2024` 年）$\rightarrow$ B05 暖区基线完整样本 $\mathcal{S}_{\text{B05}}$（11 站，$N = 767$）与冷区基线完整样本 $\mathcal{S}_{\text{Cold,B05}}$（10 站，$N = 716$）；
- 逐日气温覆盖流失：缺站数、整年无日温站年数、花后窗口 `[d0, d0+6]` 内含 1–6 天缺测或质控标记（`QFLAG != ""`）的不完整窗口站年数、仅有 `TMAX/TMIN` 而无直接 `TAVG` 的站年数、来源构成（纯 GHCN-Daily vs 经核验补充的 JMA `daily_s1`）$\rightarrow$ 最终锁定完整直接日均温主样本 $\mathcal{S}_{\text{daily}}$（及独立二极值中点完整样本 $\mathcal{S}_{\text{mid}}$）。

在暖区核心集上，将 B05 原始估计 $\hat{\beta}_{\text{spline}|\mathcal{S}_{\text{B05}}}$ 到 B06 实测日均温估计 $\hat{\beta}_{\text{daily}|\mathcal{S}_{\text{daily}}}$ 的总变化精确分解为两项可加分量，并量化温度测量误差本身：
1. **样本缺测选择差异（Sample-Selection / Attrition Shift）**：
   $$\Delta\hat{\beta}_{\text{sample}} = \hat{\beta}_{\text{spline}|\mathcal{S}_{\text{daily}}} - \hat{\beta}_{\text{spline}|\mathcal{S}_{\text{B05}}}$$
   同时对比入选集 $\mathcal{S}_{\text{daily}}$ 与流失集 $\mathcal{S}_{\text{B05}} \setminus \mathcal{S}_{\text{daily}}$ 在年份分布、$T_{\text{NDJ}}$、$d_0$、$A_7$、$\Delta D$ 上的差异，检验缺测是否与年代或冬温相关。
2. **真实温度测量差异（Temperature Measurement Error Audit on $\mathcal{S}_{\text{daily}}$）**：
   在同一完整样本 $\mathcal{S}_{\text{daily}}$ 上计算插值误差 $e_{iy} = T_{\text{post7},iy}^{\text{(spline)}} - T_{\text{post7},iy}^{\text{(daily\_tavg)}}$ 的均值偏差（Mean Bias）、平均绝对误差（MAE）、均方根误差（RMSE）、超 `0.5°C` / `1.0°C` / `2.0°C` 比例，并回归检验插值误差 $e_{iy}$ 是否与前冬温度 $T_{\text{NDJ},iy}$（在控制站点 FE 与 $d_0$ 后）存在系统性条件相关：
   $$e_{iy} = \alpha_i + \theta_{W} T_{\text{NDJ},iy} + \theta_{d} d_{0,iy} + \eta_{iy}$$
   这一回归直接测出“暖冬年份月插值是否系统性高估了花后 7 天真实气温（$\theta_W > 0$）”。
3. **同样本控制效应差异（Same-Sample Measurement-Control Effect Shift）**：
   $$\Delta\hat{\beta}_{\text{meas}} = \hat{\beta}_{\text{daily}|\mathcal{S}_{\text{daily}}} - \hat{\beta}_{\text{spline}|\mathcal{S}_{\text{daily}}}$$
   采用成对整年分块自助法（同一自助抽样年内同步重估插值列与实测列）给出 $\Delta\hat{\beta}_{\text{meas}}$ 与保留率 $R$ 的精确 95% 置信区间。

### 2. B05“同温配对”容差越界核查与真日温重匹配（Iso-Thermal Pair Tolerance Audit）
- **原配对越界率核查**：复现 B05 在同站内构造的月插值准同温配对规则（同一站点内 $|\Delta T_{\text{post7}}^{\text{(spline)}}| \le 0.5^\circ\text{C}$，$|\Delta d_0| \le 5\text{ d}$，且冬温差 $|\Delta T_{\text{NDJ}}| \ge 1.0^\circ\text{C}$）。在双方站年均具有完整实测日均温的所有配对上，精确统计：
  1. 有多少比例（`%`）的原“同温”配对在真实日均温下**越出 $0.5^\circ\text{C}$ 容差**（$|\Delta T_{\text{post7}}^{\text{(daily\_tavg)}}| > 0.5^\circ\text{C}$）乃至越出 $1.0^\circ\text{C}$、$1.5^\circ\text{C}$；
  2. 在这些原配对中，暖冬年减冷冬年的真实花后日均温差 $\overline{\Delta T_{\text{post7}}^{\text{(daily\_tavg)}}}$ 是否显著偏冷（即残留未控花冷偏差）；
  3. 仅保留真日温仍满足 $|\Delta T_{\text{post7}}^{\text{(daily\_tavg)}}| \le 0.5^\circ\text{C}$ 的幸存配对，以及在 $\mathcal{S}_{\text{daily}}$ 上直接按真实日均温 $|\Delta T_{\text{post7}}^{\text{(daily\_tavg)}}| \le 0.5^\circ\text{C}$（及严苛容差 $\le 0.25^\circ\text{C}$）**重新构造的全部同站真同温配对**（兼报无放回贪心一对一不重叠配对），检验暖冬减冷冬的 $\overline{\Delta A_7}$ 与 $\overline{\Delta(\Delta D)}$。

### 3. 短时冷暖异常、花后未开满期截断检查、冷区对照与最不利站年保留
- **短时冷暖异常（Synoptic Cold/Warm Anomalies）**：利用连续 7 日逐日序列 $T_{d_0}, \dots, T_{d_0+6}$，构造高频天气特征：(a) 7 日最低单日均温 $T_{\min7}^{\text{(tavg)}}$（若有 `TMIN` 另算单日绝对最低温 $\min_{k} T_{\min,d_0+k}$）；(b) 花冷寒潮日数 $C_{<10^\circ\text{C}} = \sum_{k=0}^6 \mathbb{I}(T_{d_0+k} < 10^\circ\text{C})$；(c) 7 日内温度日际标准差 $\text{SD}_7$ 与前后半窗温差 $(T_{d_0+4..d_0+6} - T_{d_0..d_0+2})$。检验在控制 7 日实测均值 $T_{\text{post7}}^{\text{(daily\_tavg)}}$ 之外，叠加短时寒潮/降温指标是否进一步解释或削弱冬温效应。
- **固定 7 日窗口 vs 实际花期窗口核查**：主模型严格按事前固定窗口 $[d_0, d_0+6]$ 定义（避免以结局 $\Delta D$ 决定自变量窗口长度的内生反向因果）；另作诊断检查验证 $A_7$ 判定完全由 $[d_0, d_0+7]$ 决定，不受 $d_0+7$ 之后气温影响。
- **未确认缺失盛花日边界核查**：对暖区已开花但缺盛花记录（`OPENED_MISSING_FULL_UNCONFIRMED`）且具有完整 7 日实测日温的站年，同步检验非达标边界（$A_7=0$）与最不利反向边界（$A_7=1$）。
- **保留最不利的地点和年份（Adverse Cases Retained）**：绝不事后剔除任何削弱或反转主效应的暖站或年份；在报告与主表中逐站列出全部 11 个核心暖站（外加 `鹿児島`、`種子島`、`八丈島` 与 10 个冷站）各自的同样本插值斜率与真实日温斜率，并专门列出最不利单站、最不利留一法（Leave-One-Station-Out / Leave-One-Decade-Out）结果及典型反例站年（如暖冬且真实花后偏冷但仍快开、或冷冬且真实花后温和却慢开的真实记录）。

### 4. 双重相关性不确定性量化与表达纪律
- **年份与站点双重相关性处理**：同一春季的大尺度东亚寒潮/暖脊会在多个日本台站同步出现，同一台站跨年亦可能存在序列相关。所有回归均同时报告：
  1. **站点 + 年份双向聚类稳健标准误（Two-Way Cluster-Robust SE by Station and Year，Cameron-Gelbach-Miller 小样本自由度修正）**及对应 $t$ 分布（自由度 $\min(G_{\text{station}}-1, G_{\text{year}}-1)$）95% 置信区间；
  2. **5,000 次整年分块自助法（Year-Block Bootstrap，按年份整块有放回抽样以完整保留同年跨站空间天气相关）**百分位 95% 置信区间；
  3. 针对二元结局 $A_7$，补充固定效应条件 Logit（或带站点虚拟变量 Logit 整年分块自助法平均边际效应 AME）确认非线性函数形式不会改变结论。
- **表达边界**：严格区分“给定始花日与花后 7 日实测天气的条件统计比较”与“事前实时物候预报”或“直接生理休眠机制证明”（公开地面气象站与开花/盛花日记录不含芽体休眠解除内源激素或碳水化合物生理测定，只能检验宏观物候与逐日温度观测的条件一致性；且花后 7 日实测气温在始花当日尚不可知，不能包装成始花当日的实时盛花预报器）；不宣称首次发现。

---

## 五、预定交付物清单（全部位于 `./`）

1. `PLAN.md`：本盲态预注册方案（锁定后字节级不变）。
2. `data/pilot_daily_verification.tsv`：第一阶段首批试点站元数据核对与 NOAA GHCN-Daily vs JMA 官方逐日记录逐日交叉核验表（先入表验证，再扩全站）。
3. `station_matching_and_coverage.tsv`：全部 24 个纯染井吉野樱站的 JMA–GHCN 站码映射、经纬度/海拔核对、同名异站排查、有效年份跨度、`TAVG` 与 `TMAX/TMIN` 完整 7 日窗口覆盖率及流失明细表。
4. `data/daily_post7_windows_raw.tsv` & `station_year_daily_comparison.tsv`：花后 `d0..d0+6` 逐日实测明细及站年尺度月插值 vs 实测直接日均温 vs 实测二极值中点完整对照表。
5. `main_comparisons.tsv`：主对照表（涵盖流失前后对比、同样本插值 vs 实测直接日均温 vs 二极值中点敏感性、空间批次拆分、年代拆分、短时寒潮控制、同温配对越界复核与重匹配、冷区对照、最不利单站/留一法稳健性）。
6. `sources.tsv`：全部公开免登录数据源定位、核验状态、访问入口、站码对应关系与质控规则清单。
7. `scripts/analyze_b06.py` & `scripts/verify_b06.py`：纯 Python 标准库离线可复现统计分析脚本与自动化端到端一致性自检脚本。
8. `REPORT.md` & `SELF_CHECK.md`：中文完整研究报告与逐项自检核查记录。
9. `[internal summary]`：分批写入的中文研究总结，全部核验无误后末行单独写 `DONE`。
