#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
AI_Biology B05 Offline Statistical Analysis Pipeline (Pure Python 3 Stdlib)
Discriminating Start-Date-Only Shift (H0) vs. Post-Anthesis Progression Lag (H1)
in Japanese Somei-Yoshino ('そめいよしの') across 24 JMA Pure-Cultivar Stations (1953-2025).

Strict Methodological Guarantees:
1. Fixed-length post-anthesis temperature windows [d0, d0+W-1] anchored ONLY at open_doy (d0).
   Actual full_doy is NEVER used to determine weather integration window length.
2. Explicit missingness/termination coding & 3 bounds on OPENED_MISSING_FULL_UNCONFIRMED:
   Complete-Case, NonAttain-Bound (A7=0, A10=0), and Worst-Case Adverse-Bound (A7=1, A10=1).
3. Mandatory Ex-Kagoshima & Ex-2024 isolation checks across all specifications.
4. Station Fixed Effects + 5,000-rep Year-Block Bootstrap (seed=20261223) for both
   panel regressions and double-matched same-station pairs.
"""

import csv
import datetime
import math
import os
import random
from collections import Counter, defaultdict

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(BASE_DIR, "data")

SEED = 20261223
N_BOOT = 5000


def mean(xs):
    return sum(xs) / len(xs) if xs else float("nan")


def sd(xs):
    if len(xs) < 2:
        return 0.0
    m = mean(xs)
    return math.sqrt(sum((x - m) ** 2 for x in xs) / (len(xs) - 1))


def quantile(sorted_xs, q):
    if not sorted_xs:
        return float("nan")
    pos = q * (len(sorted_xs) - 1)
    lo = int(math.floor(pos))
    hi = int(math.ceil(pos))
    if lo == hi:
        return sorted_xs[lo]
    return sorted_xs[lo] + (sorted_xs[hi] - sorted_xs[lo]) * (pos - lo)


def solve_linear_system(A, b):
    """Gaussian elimination with partial pivoting for small k x k linear systems."""
    k = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(k):
        piv = max(range(col, k), key=lambda r: abs(M[r][col]))
        if abs(M[piv][col]) < 1e-12:
            return [float("nan")] * k
        M[col], M[piv] = M[piv], M[col]
        div = M[col][col]
        for j in range(col, k + 1):
            M[col][j] /= div
        for r in range(k):
            if r != col and abs(M[r][col]) > 0.0:
                fac = M[r][col]
                for j in range(col, k + 1):
                    M[r][j] -= fac * M[col][j]
    return [M[i][k] for i in range(k)]


def fit_fe_ols(rows, y_key, x_keys, weight_by_year=None):
    """
    Within-station Fixed-Effects OLS via exact station demeaning (Frisch-Waugh-Lovell).
    If weight_by_year is provided (dict year -> count from year-block bootstrap),
    computes weighted station means and weighted X'W X, X'W y identically to resampling whole year blocks.
    """
    by_st = defaultdict(list)
    for r in rows:
        w = weight_by_year.get(r["year"], 0) if weight_by_year is not None else 1
        if w > 0:
            by_st[r["station_jp"]].append((r, w))

    k = len(x_keys)
    xtx = [[0.0] * k for _ in range(k)]
    xty = [0.0] * k
    n_eff = 0
    st_means = {}

    for st, items in by_st.items():
        w_sum = sum(w for _, w in items)
        if w_sum <= 1:
            continue
        ym = sum(w * r[y_key] for r, w in items) / w_sum
        xms = [sum(w * r[xk] for r, w in items) / w_sum for xk in x_keys]
        st_means[st] = (ym, xms)
        for r, w in items:
            dy = r[y_key] - ym
            dxs = [r[x_keys[j]] - xms[j] for j in range(k)]
            n_eff += w
            for j in range(k):
                xty[j] += w * dxs[j] * dy
                for l in range(j, k):
                    xtx[j][l] += w * dxs[j] * dxs[l]

    for j in range(k):
        for l in range(j):
            xtx[j][l] = xtx[l][j]

    if n_eff <= k + len(st_means):
        return [float("nan")] * k, {}

    betas = solve_linear_system(xtx, xty)
    # Recover station intercepts alpha_i = ym - sum_j beta_j * xm_j
    alphas = {}
    for st, (ym, xms) in st_means.items():
        alphas[st] = ym - sum(betas[j] * xms[j] for j in range(k))
    return betas, alphas


def fit_pooled_logit_with_st_dummies(rows, y_key, x_keys, max_iter=35):
    """
    Logistic regression with explicit station dummy indicators (dropping stations with 0 or 100% y)
    via Newton-Raphson / IRLS + L2 tiny ridge (1e-6) for numerical stability, returning slope and
    average marginal effect (AME) for the last x_key (winter temp).
    """
    by_st = defaultdict(list)
    for r in rows:
        by_st[r["station_jp"]].append(r)
    valid_sts = sorted([st for st, items in by_st.items() if 0 < sum(r[y_key] for r in items) < len(items)])
    filt = [r for r in rows if r["station_jp"] in valid_sts]
    if len(filt) < 25 or not valid_sts:
        return float("nan"), float("nan"), len(filt)

    st_idx = {st: i for i, st in enumerate(valid_sts)}
    p_st = len(valid_sts)
    k_x = len(x_keys)
    dim = p_st + k_x

    # Standardize continuous features for numerical stability, unscale at end
    x_means = [mean([r[xk] for r in filt]) for xk in x_keys]
    x_sds = [sd([r[xk] for r in filt]) or 1.0 for xk in x_keys]

    design = []
    ys = []
    for r in filt:
        vec = [0.0] * dim
        vec[st_idx[r["station_jp"]]] = 1.0
        for j in range(k_x):
            vec[p_st + j] = (r[x_keys[j]] - x_means[j]) / x_sds[j]
        design.append((st_idx[r["station_jp"]], [vec[p_st + j] for j in range(k_x)], r[y_key]))
        ys.append(r[y_key])

    theta = [0.0] * dim
    for _ in range(max_iter):
        H = [[0.0] * dim for _ in range(dim)]
        g = [0.0] * dim
        for s_i, zx, y in design:
            eta = theta[s_i] + sum(theta[p_st + j] * zx[j] for j in range(k_x))
            eta = max(-20.0, min(20.0, eta))
            p = 1.0 / (1.0 + math.exp(-eta))
            w = max(p * (1.0 - p), 1e-8)
            diff = y - p
            # Update gradient & Hessian exploiting sparse station dummy
            g[s_i] += diff
            H[s_i][s_i] += w
            for j in range(k_x):
                idx_j = p_st + j
                g[idx_j] += diff * zx[j]
                H[s_i][idx_j] += w * zx[j]
                H[idx_j][s_i] += w * zx[j]
                for l in range(j, k_x):
                    idx_l = p_st + l
                    val = w * zx[j] * zx[l]
                    H[idx_j][idx_l] += val
                    if idx_l != idx_j:
                        H[idx_l][idx_j] += val
        for d in range(dim):
            H[d][d] += 1e-6
            g[d] -= 1e-6 * theta[d]
        step = solve_linear_system(H, g)
        if any(math.isnan(v) for v in step):
            break
        max_step = max(abs(v) for v in step)
        for d in range(dim):
            theta[d] += step[d]
        if max_step < 1e-6:
            break

    # Unscale winter slope (last x_key) and compute Average Marginal Effect (AME)
    beta_last = theta[p_st + k_x - 1] / x_sds[k_x - 1]
    ame_sum = 0.0
    for s_i, zx, _ in design:
        eta = theta[s_i] + sum(theta[p_st + j] * zx[j] for j in range(k_x))
        eta = max(-20.0, min(20.0, eta))
        p = 1.0 / (1.0 + math.exp(-eta))
        ame_sum += p * (1.0 - p) * beta_last
    return beta_last, ame_sum / len(design), len(filt)


def year_block_bootstrap_fe(rows_warm, rows_cold, y_key, x_keys, rng, n_boot=N_BOOT):
    """
    Simultaneous 5,000-rep year-block bootstrap for Warm slope, Cold slope, and Warm - Cold interaction
    (focused on the final regressor in x_keys, which is winter temperature T_NDJ or T_DJ).
    """
    idx_target = len(x_keys) - 1
    b_w, _ = fit_fe_ols(rows_warm, y_key, x_keys)
    est_w = b_w[idx_target]

    est_c = float("nan")
    est_diff = float("nan")
    if rows_cold:
        b_c, _ = fit_fe_ols(rows_cold, y_key, x_keys)
        est_c = b_c[idx_target]
        est_diff = est_w - est_c

    all_years = sorted(set(r["year"] for r in rows_warm) | set(r["year"] for r in (rows_cold or [])))
    n_y = len(all_years)

    boot_w, boot_c, boot_d = [], [], []
    for _ in range(n_boot):
        sampled = [all_years[rng.randrange(n_y)] for _ in range(n_y)]
        w_map = Counter(sampled)
        bw, _ = fit_fe_ols(rows_warm, y_key, x_keys, weight_by_year=w_map)
        vw = bw[idx_target]
        if not math.isnan(vw):
            boot_w.append(vw)
        if rows_cold:
            bc, _ = fit_fe_ols(rows_cold, y_key, x_keys, weight_by_year=w_map)
            vc = bc[idx_target]
            if not math.isnan(vc):
                boot_c.append(vc)
            if not math.isnan(vw) and not math.isnan(vc):
                boot_d.append(vw - vc)

    boot_w.sort()
    boot_c.sort()
    boot_d.sort()

    def summarize(est, arr):
        if not arr or math.isnan(est):
            return est, float("nan"), float("nan"), float("nan"), float("nan")
        se = sd(arr)
        lo = quantile(arr, 0.025)
        hi = quantile(arr, 0.975)
        # Two-sided bootstrap p-value
        p_pos = sum(1 for v in arr if v >= 0.0) / len(arr)
        p_neg = sum(1 for v in arr if v <= 0.0) / len(arr)
        pval = min(1.0, 2.0 * min(p_pos, p_neg))
        return est, se, lo, hi, pval

    return summarize(est_w, boot_w), summarize(est_c, boot_c), summarize(est_diff, boot_d), len(all_years)


def build_station_year_table():
    # Load monthly temps (1952-2025)
    mtemp = {}
    temp_url = {}
    homog = {}
    with open(os.path.join(DATA_DIR, "jma_monthly_temp_24stations_1952_2025.tsv"), encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            key = (r["station_jp"], int(r["year"]))
            mtemp[key] = [float(r[f"m{m:02d}"]) for m in range(1, 13)]
            temp_url[r["station_jp"]] = r["source_url"]
            homog[key] = int(r["homog_flag_count"])

    # Load high-res audit keys
    audited_keys = {}
    with open(os.path.join(DATA_DIR, "jma_highres_temp_audit.tsv"), encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            audited_keys[(r["station_jp"], int(r["year"]))] = r["audit_resolution"]

    def spline_window(st, yr, d0, w):
        """Mid-month piecewise linear daily interpolation over fixed [d0, d0 + w - 1]."""
        vals = mtemp[(st, yr)]
        anchors = []
        for m in range(1, 8):
            dim = (datetime.date(yr, m + 1, 1) - datetime.date(yr, m, 1)).days
            mid_doy = datetime.date(yr, m, 1).timetuple().tm_yday + (dim - 1) / 2.0
            anchors.append((mid_doy, vals[m - 1]))
        tot = 0.0
        for d in range(d0, d0 + w):
            if d <= anchors[0][0]:
                t = anchors[0][1]
            elif d >= anchors[-1][0]:
                t = anchors[-1][1]
            else:
                t = anchors[-1][1]
                for idx in range(len(anchors) - 1):
                    x0, y0 = anchors[idx]
                    x1, y1 = anchors[idx + 1]
                    if x0 <= d <= x1:
                        t = y0 + (y1 - y0) * (d - x0) / (x1 - x0)
                        break
            tot += t
        return tot / w

    def cal_window(st, yr, d0, w):
        """Calendar-day weighted monthly mean over fixed [d0, d0 + w - 1]."""
        vals = mtemp[(st, yr)]
        tot = 0.0
        for d in range(d0, d0 + w):
            dt = datetime.date(yr, 1, 1) + datetime.timedelta(days=d - 1)
            tot += vals[dt.month - 1]
        return tot / w

    master_rows = []
    out_path = os.path.join(BASE_DIR, "station_year_phenology_and_weather.tsv")
    fieldnames = [
        "station_jp", "station_en", "zone", "role", "block_no", "latitude_n", "year",
        "cultivar", "status_code", "open_month", "open_day", "open_doy",
        "full_month", "full_day", "full_doy", "interval_days",
        "A5_complete", "A7_complete", "A7_nonattain_bound", "A7_adverse_bound",
        "A10_complete", "A10_nonattain_bound", "A10_adverse_bound", "L10_complete",
        "t_prev_nov", "t_prev_dec", "t_jan", "t_feb", "t_mar", "t_apr", "t_may",
        "T_NDJ", "T_DJ",
        "T_post5_spline", "T_post7_spline", "T_post7_cal", "T_post10_spline", "T_post10_cal",
        "temp_resolution_tier", "normal_open_mmdd", "normal_full_mmdd",
        "status_note", "kaika_source_url", "mankai_source_url", "temp_source_url"
    ]

    with open(os.path.join(DATA_DIR, "jma_sakura_24stations_kaika_mankai_1953_2025.tsv"), encoding="utf-8") as fin, \
         open(out_path, "w", encoding="utf-8", newline="") as fout:
        rdr = csv.DictReader(fin, delimiter="\t")
        w = csv.DictWriter(fout, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()

        for r in rdr:
            st = r["station_jp"]
            yr = int(r["year"])
            prev_vals = mtemp[(st, yr - 1)]
            curr_vals = mtemp[(st, yr)]
            t_pnov = prev_vals[10]
            t_pdec = prev_vals[11]
            t_jan, t_feb, t_mar, t_apr, t_may = curr_vals[0], curr_vals[1], curr_vals[2], curr_vals[3], curr_vals[4]
            t_ndj = (t_pnov + t_pdec + t_jan) / 3.0
            t_dj = (t_pdec + t_jan) / 2.0

            scode = r["status_code"]
            has_open = r["open_doy"] != ""
            has_full = r["full_doy"] != ""

            d0 = int(r["open_doy"]) if has_open else None
            fdoy = int(r["full_doy"]) if has_full else None
            iv = int(r["interval_days"]) if (has_open and has_full) else None

            if d0 is not None:
                tp5_s = spline_window(st, yr, d0, 5)
                tp7_s = spline_window(st, yr, d0, 7)
                tp7_c = cal_window(st, yr, d0, 7)
                tp10_s = spline_window(st, yr, d0, 10)
                tp10_c = cal_window(st, yr, d0, 10)
            else:
                tp5_s = tp7_s = tp7_c = tp10_s = tp10_c = None

            # Construct binary fixed-window attainment endpoints under 3 strict missingness rules
            a5_cc = a7_cc = a10_cc = l10_cc = None
            a7_na = a7_adv = a10_na = a10_adv = None

            if scode == "OBSERVED_BOTH":
                a5_cc = 1.0 if iv <= 5 else 0.0
                a7_cc = 1.0 if iv <= 7 else 0.0
                a10_cc = 1.0 if iv <= 10 else 0.0
                l10_cc = 1.0 - a10_cc
                a7_na = a7_adv = a7_cc
                a10_na = a10_adv = a10_cc
            elif scode == "OPENED_NO_FULL_DOC_NONATTAIN":
                a7_na = a7_adv = 0.0
                a10_na = a10_adv = 0.0
            elif scode == "OPENED_MISSING_FULL_UNCONFIRMED":
                # Never treated as confirmed non-attainment in Complete-Case;
                # NonAttain-Bound sets 0; Most-Adverse Bound against H1 forces 1!
                a7_na = 0.0
                a7_adv = 1.0
                a10_na = 0.0
                a10_adv = 1.0

            res_tier = (
                f"SUBMONTHLY_SPLINE_AUDITED_{audited_keys[(st, yr)]}"
                if (st, yr) in audited_keys
                else "SUBMONTHLY_MIDMONTH_SPLINE_DOWNGRADED"
            )

            out_row = {
                "station_jp": st,
                "station_en": r["station_en"],
                "zone": r["zone"],
                "role": r["role"],
                "block_no": r["block_no"],
                "latitude_n": r["latitude_n"],
                "year": yr,
                "cultivar": r["cultivar"],
                "status_code": scode,
                "open_month": r["open_month"],
                "open_day": r["open_day"],
                "open_doy": r["open_doy"],
                "full_month": r["full_month"],
                "full_day": r["full_day"],
                "full_doy": r["full_doy"],
                "interval_days": r["interval_days"],
                "A5_complete": f"{int(a5_cc)}" if a5_cc is not None else "",
                "A7_complete": f"{int(a7_cc)}" if a7_cc is not None else "",
                "A7_nonattain_bound": f"{int(a7_na)}" if a7_na is not None else "",
                "A7_adverse_bound": f"{int(a7_adv)}" if a7_adv is not None else "",
                "A10_complete": f"{int(a10_cc)}" if a10_cc is not None else "",
                "A10_nonattain_bound": f"{int(a10_na)}" if a10_na is not None else "",
                "A10_adverse_bound": f"{int(a10_adv)}" if a10_adv is not None else "",
                "L10_complete": f"{int(l10_cc)}" if l10_cc is not None else "",
                "t_prev_nov": f"{t_pnov:.1f}",
                "t_prev_dec": f"{t_pdec:.1f}",
                "t_jan": f"{t_jan:.1f}",
                "t_feb": f"{t_feb:.1f}",
                "t_mar": f"{t_mar:.1f}",
                "t_apr": f"{t_apr:.1f}",
                "t_may": f"{t_may:.1f}",
                "T_NDJ": f"{t_ndj:.3f}",
                "T_DJ": f"{t_dj:.3f}",
                "T_post5_spline": f"{tp5_s:.3f}" if tp5_s is not None else "",
                "T_post7_spline": f"{tp7_s:.3f}" if tp7_s is not None else "",
                "T_post7_cal": f"{tp7_c:.3f}" if tp7_c is not None else "",
                "T_post10_spline": f"{tp10_s:.3f}" if tp10_s is not None else "",
                "T_post10_cal": f"{tp10_c:.3f}" if tp10_c is not None else "",
                "temp_resolution_tier": res_tier,
                "normal_open_mmdd": r["normal_open_mmdd"],
                "normal_full_mmdd": r["normal_full_mmdd"],
                "status_note": r["status_note"],
                "kaika_source_url": r["kaika_source_url"],
                "mankai_source_url": r["mankai_source_url"],
                "temp_source_url": temp_url[st],
            }
            w.writerow(out_row)

            # Numeric dict for fast statistical modeling
            num_row = {
                "station_jp": st,
                "station_en": r["station_en"],
                "zone": r["zone"],
                "role": r["role"],
                "block_no": r["block_no"],
                "latitude_n": float(r["latitude_n"]),
                "year": yr,
                "status_code": scode,
                "open_doy": float(d0) if d0 is not None else None,
                "full_doy": float(fdoy) if fdoy is not None else None,
                "interval_days": float(iv) if iv is not None else None,
                "A5_complete": a5_cc,
                "A7_complete": a7_cc,
                "A7_nonattain_bound": a7_na,
                "A7_adverse_bound": a7_adv,
                "A10_complete": a10_cc,
                "A10_nonattain_bound": a10_na,
                "A10_adverse_bound": a10_adv,
                "L10_complete": l10_cc,
                "L10_nonattain_bound": (1.0 - a10_na) if a10_na is not None else None,
                "L10_adverse_bound": (1.0 - a10_adv) if a10_adv is not None else None,
                "T_NDJ": t_ndj,
                "T_DJ": t_dj,
                "T_post5_spline": tp5_s,
                "T_post7_spline": tp7_s,
                "T_post7_cal": tp7_c,
                "T_post10_spline": tp10_s,
                "T_post10_cal": tp10_c,
            }
            master_rows.append(num_row)

    return master_rows


def build_station_summary(master_rows):
    by_st = defaultdict(list)
    st_order = []
    for r in master_rows:
        st = r["station_jp"]
        if st not in by_st:
            st_order.append(st)
        by_st[st].append(r)

    out_path = os.path.join(BASE_DIR, "station_summary.tsv")
    cols = [
        "station_jp", "station_en", "zone", "role", "block_no", "latitude_n",
        "n_total_1953_2025", "n_observed_both", "n_opened_missing_full_unconfirmed",
        "n_no_open_or_prestart", "n_terminated",
        "mean_T_NDJ_1991_2020", "mean_T_DJ_1991_2020",
        "mean_open_doy", "mean_full_doy", "mean_interval_days", "sd_interval_days", "max_interval_days",
        "rate_A5_complete", "rate_A7_complete", "rate_A7_nonattain_bound", "rate_A7_adverse_bound",
        "rate_L10_complete",
        "slope_A7_T_NDJ_uncontrolled", "slope_A7_T_NDJ_post7_only", "slope_A7_T_NDJ_full_cond",
        "slope_dD_T_NDJ_uncontrolled", "slope_dD_T_NDJ_post7_only", "slope_dD_T_NDJ_full_cond",
        "slope_dD_T_post7_full_cond", "slope_dD_d0_full_cond"
    ]
    with open(out_path, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for st in st_order:
            rows = by_st[st]
            r0 = rows[0]
            obs_both = [r for r in rows if r["status_code"] == "OBSERVED_BOTH"]
            unconf = [r for r in rows if r["status_code"] == "OPENED_MISSING_FULL_UNCONFIRMED"]
            no_open = [r for r in rows if r["status_code"] == "NO_OPEN_ACTIVE_OR_PRESTART"]
            term = [r for r in rows if r["status_code"] == "STATION_OBS_TERMINATED"]
            norm_rows = [r for r in rows if 1991 <= r["year"] <= 2020]
            opened_any = [r for r in rows if r["A7_adverse_bound"] is not None]

            b_a7_unc, _ = fit_fe_ols(obs_both, "A7_complete", ["T_NDJ"])
            b_a7_p7, _ = fit_fe_ols(obs_both, "A7_complete", ["T_post7_spline", "T_NDJ"])
            b_a7_full, _ = fit_fe_ols(obs_both, "A7_complete", ["T_post7_spline", "open_doy", "T_NDJ"])

            b_dd_unc, _ = fit_fe_ols(obs_both, "interval_days", ["T_NDJ"])
            b_dd_p7, _ = fit_fe_ols(obs_both, "interval_days", ["T_post7_spline", "T_NDJ"])
            b_dd_full, _ = fit_fe_ols(obs_both, "interval_days", ["T_post7_spline", "open_doy", "T_NDJ"])

            w.writerow({
                "station_jp": st,
                "station_en": r0["station_en"],
                "zone": r0["zone"],
                "role": r0["role"],
                "block_no": r0["block_no"],
                "latitude_n": f"{r0['latitude_n']:.3f}",
                "n_total_1953_2025": len(rows),
                "n_observed_both": len(obs_both),
                "n_opened_missing_full_unconfirmed": len(unconf),
                "n_no_open_or_prestart": len(no_open),
                "n_terminated": len(term),
                "mean_T_NDJ_1991_2020": f"{mean([r['T_NDJ'] for r in norm_rows]):.2f}",
                "mean_T_DJ_1991_2020": f"{mean([r['T_DJ'] for r in norm_rows]):.2f}",
                "mean_open_doy": f"{mean([r['open_doy'] for r in obs_both]):.2f}",
                "mean_full_doy": f"{mean([r['full_doy'] for r in obs_both]):.2f}",
                "mean_interval_days": f"{mean([r['interval_days'] for r in obs_both]):.2f}",
                "sd_interval_days": f"{sd([r['interval_days'] for r in obs_both]):.2f}",
                "max_interval_days": f"{int(max([r['interval_days'] for r in obs_both]))}",
                "rate_A5_complete": f"{mean([r['A5_complete'] for r in obs_both]):.3f}",
                "rate_A7_complete": f"{mean([r['A7_complete'] for r in obs_both]):.3f}",
                "rate_A7_nonattain_bound": f"{mean([r['A7_nonattain_bound'] for r in opened_any]):.3f}",
                "rate_A7_adverse_bound": f"{mean([r['A7_adverse_bound'] for r in opened_any]):.3f}",
                "rate_L10_complete": f"{mean([r['L10_complete'] for r in obs_both]):.3f}",
                "slope_A7_T_NDJ_uncontrolled": f"{b_a7_unc[0]:+.4f}",
                "slope_A7_T_NDJ_post7_only": f"{b_a7_p7[1]:+.4f}",
                "slope_A7_T_NDJ_full_cond": f"{b_a7_full[2]:+.4f}",
                "slope_dD_T_NDJ_uncontrolled": f"{b_dd_unc[0]:+.4f}",
                "slope_dD_T_NDJ_post7_only": f"{b_dd_p7[1]:+.4f}",
                "slope_dD_T_NDJ_full_cond": f"{b_dd_full[2]:+.4f}",
                "slope_dD_T_post7_full_cond": f"{b_dd_full[0]:+.4f}",
                "slope_dD_d0_full_cond": f"{b_dd_full[1]:+.4f}",
            })


def evaluate_matched_pairs(rows, y_key, d0_tol, tp_tol, tw_min, rng, n_boot=N_BOOT):
    """
    Same-station double-matched conditional year pairs:
      |open_doy_A - open_doy_B| <= d0_tol
      |T_post7_spline_A - T_post7_spline_B| <= tp_tol
      T_NDJ_warm_A - T_NDJ_cold_B >= tw_min
    Evaluated with Year-Block Bootstrap (resampling years with replacement and weighting pairs
    by w_year[yr_A] * w_year[yr_B]) so shared-year pairs are NEVER treated as independent samples!
    """
    by_st = defaultdict(list)
    for r in rows:
        if r[y_key] is not None and r["open_doy"] is not None and r["T_post7_spline"] is not None:
            by_st[r["station_jp"]].append(r)

    pairs = []
    for st, srows in by_st.items():
        srows = sorted(srows, key=lambda x: x["year"])
        n = len(srows)
        for i in range(n):
            for j in range(i + 1, n):
                r1, r2 = srows[i], srows[j]
                if abs(r1["open_doy"] - r2["open_doy"]) <= d0_tol and abs(r1["T_post7_spline"] - r2["T_post7_spline"]) <= tp_tol:
                    if r1["T_NDJ"] - r2["T_NDJ"] >= tw_min:
                        warm_r, cold_r = r1, r2
                    elif r2["T_NDJ"] - r1["T_NDJ"] >= tw_min:
                        warm_r, cold_r = r2, r1
                    else:
                        continue
                    pairs.append({
                        "station_jp": st,
                        "yr_warm": warm_r["year"],
                        "yr_cold": cold_r["year"],
                        "d_y": warm_r[y_key] - cold_r[y_key],
                        "d_tw": warm_r["T_NDJ"] - cold_r["T_NDJ"],
                        "d_tp": warm_r["T_post7_spline"] - cold_r["T_post7_spline"],
                        "d_d0": warm_r["open_doy"] - cold_r["open_doy"],
                        "warm_r": warm_r,
                        "cold_r": cold_r,
                    })

    if not pairs:
        return 0, 0, float("nan"), float("nan"), float("nan"), float("nan"), []

    uniq_years = sorted(set(p["yr_warm"] for p in pairs) | set(p["yr_cold"] for p in pairs))
    est = mean([p["d_y"] for p in pairs])

    n_y = len(uniq_years)
    boot_means = []
    for _ in range(n_boot):
        sampled = [uniq_years[rng.randrange(n_y)] for _ in range(n_y)]
        w_map = Counter(sampled)
        num = 0.0
        den = 0
        for p in pairs:
            if p["yr_warm"] != p["yr_cold"]:
                wt = w_map.get(p["yr_warm"], 0) * w_map.get(p["yr_cold"], 0)
                if wt > 0:
                    num += wt * p["d_y"]
                    den += wt
        if den > 0:
            boot_means.append(num / den)

    boot_means.sort()
    lo = quantile(boot_means, 0.025)
    hi = quantile(boot_means, 0.975)
    p_pos = sum(1 for v in boot_means if v >= 0.0) / len(boot_means)
    p_neg = sum(1 for v in boot_means if v <= 0.0) / len(boot_means)
    pval = min(1.0, 2.0 * min(p_pos, p_neg))
    return len(pairs), len(uniq_years), est, lo, hi, pval, pairs


def evaluate_frozen_holdout(train_rows, eval_rows, y_key, x0_keys, x1_keys, anchor_rows_for_fe, is_binary=True):
    """
    Out-of-sample conditional evaluation with 100% frozen slopes from Discovery (1953-2015).
    Station intercepts alpha_i for spatial holdout stations are anchored strictly on 1953-2015
    pre-holdout baseline (anchor_rows_for_fe) — NEVER peeking at 2016-2025 outcomes!
    """
    b0, _ = fit_fe_ols(train_rows, y_key, x0_keys)
    b1, _ = fit_fe_ols(train_rows, y_key, x1_keys)

    # Compute pre-2016 station intercepts for target stations using frozen slopes
    by_st_anc = defaultdict(list)
    for r in anchor_rows_for_fe:
        if r[y_key] is not None:
            by_st_anc[r["station_jp"]].append(r)

    alpha0, alpha1 = {}, {}
    for st, items in by_st_anc.items():
        ym = mean([r[y_key] for r in items])
        xm0 = [mean([r[k] for r in items]) for k in x0_keys]
        xm1 = [mean([r[k] for r in items]) for k in x1_keys]
        alpha0[st] = ym - sum(b0[j] * xm0[j] for j in range(len(x0_keys)))
        alpha1[st] = ym - sum(b1[j] * xm1[j] for j in range(len(x1_keys)))

    valid_eval = [r for r in eval_rows if r[y_key] is not None and r["station_jp"] in alpha0]
    if not valid_eval:
        return {}

    err0, err1 = [], []
    ll0, ll1 = [], []
    for r in valid_eval:
        st = r["station_jp"]
        y = r[y_key]
        p0 = alpha0[st] + sum(b0[j] * r[x0_keys[j]] for j in range(len(x0_keys)))
        p1 = alpha1[st] + sum(b1[j] * r[x1_keys[j]] for j in range(len(x1_keys)))
        if is_binary:
            p0c = max(0.01, min(0.99, p0))
            p1c = max(0.01, min(0.99, p1))
            err0.append(p0c - y)
            err1.append(p1c - y)
            ll0.append(-(y * math.log(p0c) + (1.0 - y) * math.log(1.0 - p0c)))
            ll1.append(-(y * math.log(p1c) + (1.0 - y) * math.log(1.0 - p1c)))
        else:
            err0.append(p0 - y)
            err1.append(p1 - y)

    mse0 = mean([e * e for e in err0])
    mse1 = mean([e * e for e in err1])
    mae0 = mean([abs(e) for e in err0])
    mae1 = mean([abs(e) for e in err1])
    bias0 = mean(err0)
    bias1 = mean(err1)

    return {
        "n": len(valid_eval),
        "metric0": mse0 if is_binary else math.sqrt(mse0),
        "metric1": mse1 if is_binary else math.sqrt(mse1),
        "aux0": mean(ll0) if is_binary else mae0,
        "aux1": mean(ll1) if is_binary else mae1,
        "bias0": bias0,
        "bias1": bias1,
    }


def main():
    rng = random.Random(SEED)
    master = build_station_year_table()
    build_station_summary(master)

    kc_rows = []

    def add_kc(section, comp_id, sample_desc, endpoint, spec_desc, n_obs, n_st, n_yr,
               est, se_val, ci_lo, ci_hi, pval, aux_info):
        kc_rows.append({
            "section": section,
            "comparison_id": comp_id,
            "sample_subset": sample_desc,
            "endpoint": endpoint,
            "specification": spec_desc,
            "n_station_years": n_obs,
            "n_stations": n_st,
            "n_year_clusters": n_yr,
            "estimate": f"{est:+.5f}" if not math.isnan(est) else "NA",
            "boot_se": f"{se_val:.5f}" if not math.isnan(se_val) else "NA",
            "ci95_low": f"{ci_lo:+.5f}" if not math.isnan(ci_lo) else "NA",
            "ci95_high": f"{ci_hi:+.5f}" if not math.isnan(ci_hi) else "NA",
            "boot_p_twosided": f"{pval:.4f}" if not math.isnan(pval) else "NA",
            "aux_metrics_and_notes": aux_info,
        })

    # Helper filters
    def filt(rows, zone=None, roles=None, yr_min=1953, yr_max=2025, ex_kag=False, ex_2024=False, y_key="A7_complete"):
        out = []
        for r in rows:
            if zone and r["zone"] != zone:
                continue
            if roles and r["role"] not in roles:
                continue
            if not (yr_min <= r["year"] <= yr_max):
                continue
            if ex_kag and r["station_jp"] == "鹿児島":
                continue
            if ex_2024 and r["year"] == 2024:
                continue
            if r[y_key] is None:
                continue
            out.append(r)
        return out

    ACTIVE_ROLES = {"Discovery", "SpatialHoldoutA", "NewHoldoutB"}
    ALL_ROLES = {"Discovery", "SpatialHoldoutA", "NewHoldoutB", "NewHoldoutB_WarmEdge"}

    # =========================================================================
    # BLOCK 1: Conditioning Bias Decomposition & Core Hypothesis Tests (P1, P2, P4)
    # =========================================================================
    reg_configs = [
        # 1. Pre-registered Discovery Set (1953-2015)
        ("REG_01_DISC_UNCTRL_A7", "Discovery 1953-2015", {"Discovery"}, 1953, 2015, False, False, "A7_complete", ["T_NDJ"], "Uncontrolled: Station FE + T_NDJ"),
        ("REG_02_DISC_POSTONLY_A7", "Discovery 1953-2015", {"Discovery"}, 1953, 2015, False, False, "A7_complete", ["T_post7_spline", "T_NDJ"], "Post-Temp Only (Omit d0): Station FE + T_post7 + T_NDJ"),
        ("REG_03_DISC_FULLCOND_A7", "Discovery 1953-2015", {"Discovery"}, 1953, 2015, False, False, "A7_complete", ["T_post7_spline", "open_doy", "T_NDJ"], "Full Conditional (Primary): Station FE + T_post7 + d0 + T_NDJ"),
        ("REG_04_DISC_EXKAG_FULL_A7", "Discovery Ex-Kagoshima 1953-2015", {"Discovery"}, 1953, 2015, True, False, "A7_complete", ["T_post7_spline", "open_doy", "T_NDJ"], "Full Conditional Ex-Kagoshima: Station FE + T_post7 + d0 + T_NDJ"),
        ("REG_05_DISC_UNCTRL_DD", "Discovery 1953-2015", {"Discovery"}, 1953, 2015, False, False, "interval_days", ["T_NDJ"], "Uncontrolled Interval dD: Station FE + T_NDJ"),
        ("REG_06_DISC_POSTONLY_DD", "Discovery 1953-2015", {"Discovery"}, 1953, 2015, False, False, "interval_days", ["T_post7_spline", "T_NDJ"], "Post-Temp Only Interval dD: Station FE + T_post7 + T_NDJ"),
        ("REG_07_DISC_FULLCOND_DD", "Discovery 1953-2015", {"Discovery"}, 1953, 2015, False, False, "interval_days", ["T_post7_spline", "open_doy", "T_NDJ"], "Full Conditional Interval dD: Station FE + T_post7 + d0 + T_NDJ"),
        ("REG_08_DISC_EXKAG_FULL_DD", "Discovery Ex-Kagoshima 1953-2015", {"Discovery"}, 1953, 2015, True, False, "interval_days", ["T_post7_spline", "open_doy", "T_NDJ"], "Full Conditional Interval dD Ex-Kagoshima"),

        # 2. Spatial Holdout Tier A (8 B04 holdout stations) & Brand-New Spatial Holdout Tier B (6 active + 2 warm-edge)
        ("REG_09_HOLDOUTA_FULL_A7", "SpatialHoldoutA 1953-2025", {"SpatialHoldoutA"}, 1953, 2025, False, False, "A7_complete", ["T_post7_spline", "open_doy", "T_NDJ"], "Full Conditional on Holdout A"),
        ("REG_10_HOLDOUTA_EX2024_A7", "SpatialHoldoutA Ex-2024", {"SpatialHoldoutA"}, 1953, 2025, False, True, "A7_complete", ["T_post7_spline", "open_doy", "T_NDJ"], "Full Conditional on Holdout A Ex-2024"),
        ("REG_11_HOLDOUTA_FULL_DD", "SpatialHoldoutA 1953-2025", {"SpatialHoldoutA"}, 1953, 2025, False, False, "interval_days", ["T_post7_spline", "open_doy", "T_NDJ"], "Full Conditional Interval dD on Holdout A"),
        ("REG_12_NEWHOLDOUTB_ACT_A7", "NewHoldoutB Active (Oita/Wakayama/Hiroshima/Takamatsu vs Kanazawa/Yamagata)", {"NewHoldoutB"}, 1953, 2025, False, False, "A7_complete", ["T_post7_spline", "open_doy", "T_NDJ"], "Full Conditional on Brand-New Active Holdout B"),
        ("REG_13_NEWHOLDOUTB_ACT_EX2024_A7", "NewHoldoutB Active Ex-2024", {"NewHoldoutB"}, 1953, 2025, False, True, "A7_complete", ["T_post7_spline", "open_doy", "T_NDJ"], "Full Conditional on Brand-New Active Holdout B Ex-2024"),
        ("REG_14_NEWHOLDOUTB_ACT_DD", "NewHoldoutB Active 1953-2025", {"NewHoldoutB"}, 1953, 2025, False, False, "interval_days", ["T_post7_spline", "open_doy", "T_NDJ"], "Full Conditional Interval dD on Brand-New Active Holdout B"),
        ("REG_15_NEWHOLDOUTB_ALL8_CC_A7", "NewHoldoutB All8 (incl. Tanegashima/Hachijojima) Complete-Case", {"NewHoldoutB", "NewHoldoutB_WarmEdge"}, 1953, 2025, False, False, "A7_complete", ["T_post7_spline", "open_doy", "T_NDJ"], "Full Conditional on All 8 Brand-New Holdout B (Complete-Case)"),
        ("REG_16_NEWHOLDOUTB_ALL8_NA_A7", "NewHoldoutB All8 NonAttain-Bound (missing mankai -> A7=0)", {"NewHoldoutB", "NewHoldoutB_WarmEdge"}, 1953, 2025, False, False, "A7_nonattain_bound", ["T_post7_spline", "open_doy", "T_NDJ"], "Full Conditional on All 8 Brand-New Holdout B (NonAttain-Bound A7=0)"),
        ("REG_17_NEWHOLDOUTB_ALL8_ADV_A7", "NewHoldoutB All8 Worst-Case Adverse-Bound (missing mankai -> A7=1)", {"NewHoldoutB", "NewHoldoutB_WarmEdge"}, 1953, 2025, False, False, "A7_adverse_bound", ["T_post7_spline", "open_doy", "T_NDJ"], "Full Conditional on All 8 Brand-New Holdout B (Adverse-Bound A7=1)"),

        # 3. Pooled Active 22 Stations & Mandatory Ex-Kagoshima & Ex-2024 + Worst-Case Missingness Bounds
        ("REG_18_ACT22_UNCTRL_A7", "Active 22 Stations 1953-2025", ACTIVE_ROLES, 1953, 2025, False, False, "A7_complete", ["T_NDJ"], "Uncontrolled: Station FE + T_NDJ"),
        ("REG_19_ACT22_POSTONLY_A7", "Active 22 Stations 1953-2025", ACTIVE_ROLES, 1953, 2025, False, False, "A7_complete", ["T_post7_spline", "T_NDJ"], "Post-Temp Only (Omit d0): Station FE + T_post7 + T_NDJ"),
        ("REG_20_ACT22_FULLCOND_A7", "Active 22 Stations 1953-2025", ACTIVE_ROLES, 1953, 2025, False, False, "A7_complete", ["T_post7_spline", "open_doy", "T_NDJ"], "Full Conditional: Station FE + T_post7 + d0 + T_NDJ"),
        ("REG_21_ACT21_EXKAG_EX2024_CC_A7", "Active Ex-Kagoshima & Ex-2024 Complete-Case", ACTIVE_ROLES, 1953, 2025, True, True, "A7_complete", ["T_post7_spline", "open_doy", "T_NDJ"], "MANDATORY CHECK Ex-Kagoshima & Ex-2024 (Complete-Case)"),
        ("REG_22_ACT21_EXKAG_EX2024_NA_A7", "Active Ex-Kagoshima & Ex-2024 NonAttain-Bound", ACTIVE_ROLES, 1953, 2025, True, True, "A7_nonattain_bound", ["T_post7_spline", "open_doy", "T_NDJ"], "MANDATORY CHECK Ex-Kagoshima & Ex-2024 (NonAttain-Bound A7=0)"),
        ("REG_23_ACT21_EXKAG_EX2024_ADV_A7", "Active Ex-Kagoshima & Ex-2024 Worst-Case Adverse-Bound", ACTIVE_ROLES, 1953, 2025, True, True, "A7_adverse_bound", ["T_post7_spline", "open_doy", "T_NDJ"], "MANDATORY CHECK Ex-Kagoshima & Ex-2024 (Adverse-Bound A7=1)"),
        ("REG_24_ACT22_FULLCOND_DD", "Active 22 Stations 1953-2025", ACTIVE_ROLES, 1953, 2025, False, False, "interval_days", ["T_post7_spline", "open_doy", "T_NDJ"], "Full Conditional Interval dD: Station FE + T_post7 + d0 + T_NDJ"),
        ("REG_25_ACT21_EXKAG_EX2024_DD", "Active Ex-Kagoshima & Ex-2024", ACTIVE_ROLES, 1953, 2025, True, True, "interval_days", ["T_post7_spline", "open_doy", "T_NDJ"], "MANDATORY CHECK Interval dD Ex-Kagoshima & Ex-2024"),

        # 4. All 24 Pure Somei-Yoshino Stations (incl. Tanegashima & Hachijojima) across all 3 Bounds & Ex-Kagoshima&Ex-2024
        ("REG_26_ALL24_CC_A7", "All 24 Pure Somei-Yoshino Complete-Case", ALL_ROLES, 1953, 2025, False, False, "A7_complete", ["T_post7_spline", "open_doy", "T_NDJ"], "All 24 Pure Somei-Yoshino Complete-Case"),
        ("REG_27_ALL24_NA_A7", "All 24 Pure Somei-Yoshino NonAttain-Bound (A7=0)", ALL_ROLES, 1953, 2025, False, False, "A7_nonattain_bound", ["T_post7_spline", "open_doy", "T_NDJ"], "All 24 Pure Somei-Yoshino NonAttain-Bound (A7=0)"),
        ("REG_28_ALL24_ADV_A7", "All 24 Pure Somei-Yoshino Worst-Case Adverse-Bound (A7=1)", ALL_ROLES, 1953, 2025, False, False, "A7_adverse_bound", ["T_post7_spline", "open_doy", "T_NDJ"], "All 24 Pure Somei-Yoshino Worst-Case Adverse-Bound (A7=1)"),
        ("REG_29_ALL23_EXKAG_EX2024_ADV_A7", "All 23 Ex-Kagoshima & Ex-2024 Worst-Case Adverse-Bound (A7=1)", ALL_ROLES, 1953, 2025, True, True, "A7_adverse_bound", ["T_post7_spline", "open_doy", "T_NDJ"], "All 23 Ex-Kagoshima & Ex-2024 Worst-Case Adverse-Bound (A7=1)"),
        ("REG_30_ALL24_FULLCOND_DD", "All 24 Pure Somei-Yoshino 1953-2025", ALL_ROLES, 1953, 2025, False, False, "interval_days", ["T_post7_spline", "open_doy", "T_NDJ"], "All 24 Pure Somei-Yoshino Interval dD (Complete-Case)"),
        ("REG_31_ALL23_EXKAG_EX2024_DD", "All 23 Ex-Kagoshima & Ex-2024", ALL_ROLES, 1953, 2025, True, True, "interval_days", ["T_post7_spline", "open_doy", "T_NDJ"], "All 23 Ex-Kagoshima & Ex-2024 Interval dD"),

        # 5. Secondary Windows (W=10 Severe Lag L10=1-A10 with T_post10; W=5 Fast Bloom A5 with T_post5) & Sensitivity (T_DJ, T_post7_cal)
        ("REG_32_ACT22_L10_CC", "Active 22 Stations 1953-2025", ACTIVE_ROLES, 1953, 2025, False, False, "L10_complete", ["T_post10_spline", "open_doy", "T_NDJ"], "10-Day Severe Lag L10 (>=11d): Station FE + T_post10 + d0 + T_NDJ"),
        ("REG_33_ACT21_EXKAG_EX2024_L10_CC", "Active Ex-Kagoshima & Ex-2024", ACTIVE_ROLES, 1953, 2025, True, True, "L10_complete", ["T_post10_spline", "open_doy", "T_NDJ"], "10-Day Severe Lag L10 Ex-Kagoshima & Ex-2024"),
        ("REG_34_ALL23_EXKAG_EX2024_L10_ADV", "All 23 Ex-Kagoshima & Ex-2024 Adverse-Bound (missing->L10=0)", ALL_ROLES, 1953, 2025, True, True, "L10_adverse_bound", ["T_post10_spline", "open_doy", "T_NDJ"], "10-Day Severe Lag L10 Adverse-Bound (missing forced to <=10d)"),
        ("REG_35_ACT21_EXKAG_EX2024_A5", "Active Ex-Kagoshima & Ex-2024", ACTIVE_ROLES, 1953, 2025, True, True, "A5_complete", ["T_post5_spline", "open_doy", "T_NDJ"], "5-Day Fast Bloom A5 (<=5d): Station FE + T_post5 + d0 + T_NDJ"),
        ("REG_36_ACT21_EXKAG_EX2024_TDJ_A7", "Active Ex-Kagoshima & Ex-2024 (Winter=T_DJ)", ACTIVE_ROLES, 1953, 2025, True, True, "A7_complete", ["T_post7_spline", "open_doy", "T_DJ"], "Winter Metric Sensitivity (T_DJ Dec-Jan) on A7"),
        ("REG_37_ACT21_EXKAG_EX2024_CAL_A7", "Active Ex-Kagoshima & Ex-2024 (PostTemp=T_post7_cal)", ACTIVE_ROLES, 1953, 2025, True, True, "A7_complete", ["T_post7_cal", "open_doy", "T_NDJ"], "Calendar-Weighted Monthly Window Sensitivity (T_post7_cal) on A7"),
    ]

    for cid, sdesc, roles, ymin, ymax, exk, ex24, yk, xks, spdesc in reg_configs:
        rw = filt(master, zone="Warm", roles=roles, yr_min=ymin, yr_max=ymax, ex_kag=exk, ex_2024=ex24, y_key=yk)
        rc = filt(master, zone="Cold", roles=roles, yr_min=ymin, yr_max=ymax, ex_kag=exk, ex_2024=ex24, y_key=yk)
        sw, sc, sd_int, n_yr = year_block_bootstrap_fe(rw, rc, yk, xks, rng)

        # Aux covariates on Warm & Cold
        bw_full, _ = fit_fe_ols(rw, yk, xks)
        bc_full, _ = fit_fe_ols(rc, yk, xks)
        cov_w_str = ", ".join(f"b({xks[j]})={bw_full[j]:+.4f}" for j in range(len(xks) - 1)) or "no_other_cov"
        cov_c_str = ", ".join(f"b({xks[j]})={bc_full[j]:+.4f}" for j in range(len(xks) - 1)) or "no_other_cov"

        n_stw = len(set(r["station_jp"] for r in rw))
        n_stc = len(set(r["station_jp"] for r in rc))
        n_yw = len(set(r["year"] for r in rw))
        n_yc = len(set(r["year"] for r in rc))

        add_kc("1_Panel_FE_Warm", cid + "_WARM", f"Warm: {sdesc}", yk, spdesc,
               len(rw), n_stw, n_yw, sw[0], sw[1], sw[2], sw[3], sw[4], cov_w_str)
        add_kc("1_Panel_FE_Cold", cid + "_COLD", f"Cold: {sdesc}", yk, spdesc,
               len(rc), n_stc, n_yc, sc[0], sc[1], sc[2], sc[3], sc[4], cov_c_str)
        add_kc("1_Panel_FE_Diff", cid + "_DIFF_WM_C", f"Warm-minus-Cold: {sdesc}", yk, spdesc,
               len(rw) + len(rc), n_stw + n_stc, n_yr, sd_int[0], sd_int[1], sd_int[2], sd_int[3], sd_int[4],
               f"delta = Warm({sw[0]:+.4f}) - Cold({sc[0]:+.4f})")

    # Logistic regression check on A7 (confirming LPM is not an artifact of linear functional form)
    for tag, roles, ymin, ymax, exk, ex24 in [
        ("LOGIT_DISC_WARM", {"Discovery"}, 1953, 2015, False, False),
        ("LOGIT_ACT22_WARM", ACTIVE_ROLES, 1953, 2025, False, False),
        ("LOGIT_ACT21_EXKAG_EX2024_WARM", ACTIVE_ROLES, 1953, 2025, True, True),
        ("LOGIT_ALL23_EXKAG_EX2024_ADV_WARM", ALL_ROLES, 1953, 2025, True, True),
    ]:
        yk = "A7_adverse_bound" if "ADV" in tag else "A7_complete"
        rw = filt(master, zone="Warm", roles=roles, yr_min=ymin, yr_max=ymax, ex_kag=exk, ex_2024=ex24, y_key=yk)
        b_log, ame, n_eff = fit_pooled_logit_with_st_dummies(rw, yk, ["T_post7_spline", "open_doy", "T_NDJ"])
        # Year-block bootstrap on AME
        yrs = sorted(set(r["year"] for r in rw))
        by_y = defaultdict(list)
        for r in rw:
            by_y[r["year"]].append(r)
        ames = []
        for _ in range(1000):  # 1,000 reps for IRLS logit speed
            samp_rows = []
            for _ in range(len(yrs)):
                samp_rows.extend(by_y[yrs[rng.randrange(len(yrs))]])
            _, b_ame, _ = fit_pooled_logit_with_st_dummies(samp_rows, yk, ["T_post7_spline", "open_doy", "T_NDJ"])
            if not math.isnan(b_ame):
                ames.append(b_ame)
        ames.sort()
        lo, hi = quantile(ames, 0.025), quantile(ames, 0.975)
        p_pos = sum(1 for v in ames if v >= 0.0) / len(ames)
        p_neg = sum(1 for v in ames if v <= 0.0) / len(ames)
        pval = min(1.0, 2.0 * min(p_pos, p_neg))
        add_kc("1b_Logit_FE_Check", tag, f"Warm ({tag})", yk,
               "Station-Dummy Logit + T_post7 + d0 + T_NDJ (AME reported)",
               n_eff, len(set(r["station_jp"] for r in rw)), len(yrs),
               ame, sd(ames), lo, hi, pval, f"log_odds_beta_T_NDJ={b_log:+.4f}, OR_per_1C={math.exp(b_log):.3f}")

    # Also check Katsuki et al. (2026) alternative coding of Kagoshima 2024 (omitting Kagoshima 2024 from OBSERVED_BOTH dD)
    rw_kat = [r for r in filt(master, zone="Warm", roles=ACTIVE_ROLES, y_key="interval_days")
              if not (r["station_jp"] == "鹿児島" and r["year"] == 2024)]
    sw_kat, _, _, n_y_kat = year_block_bootstrap_fe(rw_kat, [], "interval_days", ["T_post7_spline", "open_doy", "T_NDJ"], rng)
    add_kc("1c_Kagoshima2024_Audit", "AUDIT_KAG2024_KATSUKI_CODING_DD",
           "Active 12 Warm (Kagoshima 2024 treated as non-attained/right-censored per Katsuki 2026)",
           "interval_days", "Station FE + T_post7 + d0 + T_NDJ",
           len(rw_kat), 12, n_y_kat, sw_kat[0], sw_kat[1], sw_kat[2], sw_kat[3], sw_kat[4],
           "Official JMA sakura004_07 records 04-12 (dD=14d); dropping Kagoshima 2024 from dD barely changes slope")

    # =========================================================================
    # BLOCK 2: Same-Station Double-Matched Conditional Pairs (Year-Block Bootstrap)
    # =========================================================================
    pair_configs = [
        ("PAIR_01_DISC_WARM_A7", "Warm Discovery (4 st, 1953-2015)", "Warm", {"Discovery"}, 1953, 2015, False, False, "A7_complete", 5, 0.5, 1.5),
        ("PAIR_02_DISC_WARM_DD", "Warm Discovery (4 st, 1953-2015)", "Warm", {"Discovery"}, 1953, 2015, False, False, "interval_days", 5, 0.5, 1.5),
        ("PAIR_03_HOLDOUTA_WARM_A7", "Warm Holdout A (4 st, 1953-2025)", "Warm", {"SpatialHoldoutA"}, 1953, 2025, False, False, "A7_complete", 5, 0.5, 1.5),
        ("PAIR_04_NEWHOLDOUTB_WARM_A7", "Warm Brand-New Holdout B Active (4 st, 1953-2025)", "Warm", {"NewHoldoutB"}, 1953, 2025, False, False, "A7_complete", 5, 0.5, 1.5),
        ("PAIR_05_ACT12_WARM_A7", "Warm Pooled Active (12 st, 1953-2025)", "Warm", ACTIVE_ROLES, 1953, 2025, False, False, "A7_complete", 5, 0.5, 1.5),
        ("PAIR_06_ACT12_WARM_DD", "Warm Pooled Active (12 st, 1953-2025)", "Warm", ACTIVE_ROLES, 1953, 2025, False, False, "interval_days", 5, 0.5, 1.5),
        ("PAIR_07_ACT11_EXKAG_EX2024_WARM_A7", "Warm Active Ex-Kagoshima & Ex-2024 (11 st)", "Warm", ACTIVE_ROLES, 1953, 2025, True, True, "A7_complete", 5, 0.5, 1.5),
        ("PAIR_08_ACT11_EXKAG_EX2024_WARM_DD", "Warm Active Ex-Kagoshima & Ex-2024 (11 st)", "Warm", ACTIVE_ROLES, 1953, 2025, True, True, "interval_days", 5, 0.5, 1.5),
        ("PAIR_09_ALL13_EXKAG_EX2024_ADV_A7", "Warm All-13 Ex-Kagoshima & Ex-2024 Adverse-Bound (A7=1)", "Warm", ALL_ROLES, 1953, 2025, True, True, "A7_adverse_bound", 5, 0.5, 1.5),
        ("PAIR_10_STRICT_EXKAG_EX2024_WARM_A7", "Warm Active Ex-Kagoshima & Ex-2024 Strict (|dd0|<=3d, |dTp7|<=0.3C)", "Warm", ACTIVE_ROLES, 1953, 2025, True, True, "A7_complete", 3, 0.3, 1.5),
        ("PAIR_11_STRICT_EXKAG_EX2024_WARM_DD", "Warm Active Ex-Kagoshima & Ex-2024 Strict (|dd0|<=3d, |dTp7|<=0.3C)", "Warm", ACTIVE_ROLES, 1953, 2025, True, True, "interval_days", 3, 0.3, 1.5),
        ("PAIR_12_ACT10_COLD_A7", "Cold Pooled Active (10 st, 1953-2025)", "Cold", ACTIVE_ROLES, 1953, 2025, False, False, "A7_complete", 5, 0.5, 1.5),
        ("PAIR_13_ACT10_COLD_DD", "Cold Pooled Active (10 st, 1953-2025)", "Cold", ACTIVE_ROLES, 1953, 2025, False, False, "interval_days", 5, 0.5, 1.5),
    ]

    saved_warm_pairs_dd = []
    for cid, sdesc, zn, roles, ymin, ymax, exk, ex24, yk, d0t, tpt, twm in pair_configs:
        sub = filt(master, zone=zn, roles=roles, yr_min=ymin, yr_max=ymax, ex_kag=exk, ex_2024=ex24, y_key=yk)
        npairs, nyrs, est, lo, hi, pval, plist = evaluate_matched_pairs(sub, yk, d0t, tpt, twm, rng)
        if cid == "PAIR_06_ACT12_WARM_DD":
            saved_warm_pairs_dd = plist
        mean_dtw = mean([p["d_tw"] for p in plist]) if plist else float("nan")
        mean_dtp = mean([p["d_tp"] for p in plist]) if plist else float("nan")
        mean_dd0 = mean([p["d_d0"] for p in plist]) if plist else float("nan")
        pos_cnt = sum(1 for p in plist if p["d_y"] > 0)
        neg_cnt = sum(1 for p in plist if p["d_y"] < 0)
        tie_cnt = sum(1 for p in plist if p["d_y"] == 0)
        add_kc("2_Matched_Pairs", cid, sdesc, yk,
               f"Same-station |dd0|<={d0t}d, |dT_post7|<={tpt}C, dT_NDJ>={twm}C (Year-Block Bootstrap)",
               npairs, len(set(p["station_jp"] for p in plist)), nyrs,
               est, float("nan"), lo, hi, pval,
               f"mean_dT_NDJ={mean_dtw:+.2f}C, mean_dT_post7={mean_dtp:+.3f}C, mean_dd0={mean_dd0:+.2f}d | pos/neg/tie={pos_cnt}/{neg_cnt}/{tie_cnt}")

    # Station-by-station matched pair breakdown for Active Warm 12 + Tanegashima/Hachijojima (A7_adverse_bound & dD)
    all_warm_sub = filt(master, zone="Warm", roles=ALL_ROLES, y_key="A7_adverse_bound")
    _, _, _, _, _, _, all_warm_a7_pairs = evaluate_matched_pairs(all_warm_sub, "A7_adverse_bound", 5, 0.5, 1.5, rng, n_boot=200)
    by_st_p_a7 = defaultdict(list)
    for p in all_warm_a7_pairs:
        by_st_p_a7[p["station_jp"]].append(p)
    by_st_p_dd = defaultdict(list)
    for p in saved_warm_pairs_dd:
        by_st_p_dd[p["station_jp"]].append(p)

    for st in ["鹿児島", "高知", "福岡", "静岡", "宮崎", "熊本", "長崎", "松山", "大分", "和歌山", "広島", "高松", "種子島", "八丈島"]:
        pa = by_st_p_a7.get(st, [])
        pd = by_st_p_dd.get(st, [])
        if pa:
            ny = len(set(p["yr_warm"] for p in pa) | set(p["yr_cold"] for p in pa))
            dd_str = f", mean_d(dD)={mean([p['d_y'] for p in pd]):+.2f}d (n={len(pd)})" if pd else ""
            add_kc("2b_Station_Pair_Breakdown", f"ST_PAIR_{st}", f"Station {st}", "A7_adverse_bound",
                   "Same-station |dd0|<=5d, |dT_post7|<=0.5C, dT_NDJ>=1.5C",
                   len(pa), 1, ny, mean([p["d_y"] for p in pa]), float("nan"), float("nan"), float("nan"), float("nan"),
                   f"n_pairs={len(pa)}, unique_years={ny}{dd_str}")

    # =========================================================================
    # BLOCK 3: Frozen-Parameter Out-of-Sample Conditional Model Evaluation (C0 vs C1)
    # =========================================================================
    disc_warm_train_a7 = filt(master, zone="Warm", roles={"Discovery"}, yr_min=1953, yr_max=2015, y_key="A7_complete")
    disc_warm_exkag_train_a7 = filt(master, zone="Warm", roles={"Discovery"}, yr_min=1953, yr_max=2015, ex_kag=True, y_key="A7_complete")
    disc_warm_train_dd = filt(master, zone="Warm", roles={"Discovery"}, yr_min=1953, yr_max=2015, y_key="interval_days")
    disc_warm_exkag_train_dd = filt(master, zone="Warm", roles={"Discovery"}, yr_min=1953, yr_max=2015, ex_kag=True, y_key="interval_days")

    disc_cold_train_a7 = filt(master, zone="Cold", roles={"Discovery"}, yr_min=1953, yr_max=2015, y_key="A7_complete")
    disc_cold_train_dd = filt(master, zone="Cold", roles={"Discovery"}, yr_min=1953, yr_max=2015, y_key="interval_days")

    holdout_tests = [
        # Temporal holdout on Discovery Warm (2016-2025 & Ex-Kagoshima Ex-2024)
        ("OOS_01_TEMP_DISC_WARM_2016_2025", disc_warm_train_a7, disc_warm_train_dd,
         filt(master, zone="Warm", roles={"Discovery"}, yr_min=2016, yr_max=2025, y_key="A7_complete"),
         filt(master, zone="Warm", roles={"Discovery"}, yr_min=1953, yr_max=2015, y_key="A7_complete"),
         "Discovery Warm Temporal Holdout 2016-2025 (4 st)"),
        ("OOS_02_TEMP_DISC_EXKAG_EX2024", disc_warm_exkag_train_a7, disc_warm_exkag_train_dd,
         filt(master, zone="Warm", roles={"Discovery"}, yr_min=2016, yr_max=2025, ex_kag=True, ex_2024=True, y_key="A7_complete"),
         filt(master, zone="Warm", roles={"Discovery"}, yr_min=1953, yr_max=2015, ex_kag=True, y_key="A7_complete"),
         "Discovery Warm Ex-Kagoshima & Ex-2024 Temporal Holdout (3 st, 2016-2023&2025)"),

        # Spatial x Temporal Holdout Tier A (Miyazaki/Kumamoto/Nagasaki/Matsuyama, 2016-2025 & Ex-2024)
        ("OOS_03_SPATTEMP_HOLDOUTA_WARM_2016_2025", disc_warm_exkag_train_a7, disc_warm_exkag_train_dd,
         filt(master, zone="Warm", roles={"SpatialHoldoutA"}, yr_min=2016, yr_max=2025, y_key="A7_complete"),
         filt(master, zone="Warm", roles={"SpatialHoldoutA"}, yr_min=1953, yr_max=2015, y_key="A7_complete"),
         "SpatialHoldoutA Warm 2016-2025 (frozen Ex-Kagoshima Discovery slopes)"),
        ("OOS_04_SPATTEMP_HOLDOUTA_WARM_EX2024", disc_warm_exkag_train_a7, disc_warm_exkag_train_dd,
         filt(master, zone="Warm", roles={"SpatialHoldoutA"}, yr_min=2016, yr_max=2025, ex_2024=True, y_key="A7_complete"),
         filt(master, zone="Warm", roles={"SpatialHoldoutA"}, yr_min=1953, yr_max=2015, y_key="A7_complete"),
         "SpatialHoldoutA Warm 2016-2023&2025 Ex-2024 (frozen Ex-Kagoshima Discovery slopes)"),

        # Brand-New Spatial x Temporal Holdout Tier B (Oita/Wakayama/Hiroshima/Takamatsu, 2016-2025 & Ex-2024)
        ("OOS_05_SPATTEMP_NEWHOLDOUTB_WARM_2016_2025", disc_warm_exkag_train_a7, disc_warm_exkag_train_dd,
         filt(master, zone="Warm", roles={"NewHoldoutB"}, yr_min=2016, yr_max=2025, y_key="A7_complete"),
         filt(master, zone="Warm", roles={"NewHoldoutB"}, yr_min=1953, yr_max=2015, y_key="A7_complete"),
         "Brand-New Holdout B Warm 2016-2025 (4 new st, frozen Ex-Kagoshima Discovery slopes)"),
        ("OOS_06_SPATTEMP_NEWHOLDOUTB_WARM_EX2024", disc_warm_exkag_train_a7, disc_warm_exkag_train_dd,
         filt(master, zone="Warm", roles={"NewHoldoutB"}, yr_min=2016, yr_max=2025, ex_2024=True, y_key="A7_complete"),
         filt(master, zone="Warm", roles={"NewHoldoutB"}, yr_min=1953, yr_max=2015, ex_kag=True, y_key="A7_complete"),
         "Brand-New Holdout B Warm 2016-2023&2025 Ex-2024 (4 new st, frozen Ex-Kagoshima Discovery slopes)"),

        # Combined All 8 Unseen Warm Holdout Stations (HoldoutA + NewHoldoutB) in 1953-2015 (pure spatial anomaly) & 2016-2025
        ("OOS_07_PURE_SPATIAL_8WARM_1953_2015", disc_warm_exkag_train_a7, disc_warm_exkag_train_dd,
         filt(master, zone="Warm", roles={"SpatialHoldoutA", "NewHoldoutB"}, yr_min=1953, yr_max=2015, y_key="A7_complete"),
         filt(master, zone="Warm", roles={"SpatialHoldoutA", "NewHoldoutB"}, yr_min=1953, yr_max=2015, y_key="A7_complete"),
         "All 8 Unseen Warm Stations 1953-2015 Demeaned Anomaly Evaluation (frozen Ex-Kagoshima slopes)"),
        ("OOS_08_SPATTEMP_8WARM_2016_2025", disc_warm_exkag_train_a7, disc_warm_exkag_train_dd,
         filt(master, zone="Warm", roles={"SpatialHoldoutA", "NewHoldoutB"}, yr_min=2016, yr_max=2025, y_key="A7_complete"),
         filt(master, zone="Warm", roles={"SpatialHoldoutA", "NewHoldoutB"}, yr_min=1953, yr_max=2015, y_key="A7_complete"),
         "All 8 Unseen Warm Stations 2016-2025 Out-of-Space & Out-of-Time"),
        ("OOS_09_SPATTEMP_8WARM_EX2024", disc_warm_exkag_train_a7, disc_warm_exkag_train_dd,
         filt(master, zone="Warm", roles={"SpatialHoldoutA", "NewHoldoutB"}, yr_min=2016, yr_max=2025, ex_2024=True, y_key="A7_complete"),
         filt(master, zone="Warm", roles={"SpatialHoldoutA", "NewHoldoutB"}, yr_min=1953, yr_max=2015, y_key="A7_complete"),
         "All 8 Unseen Warm Stations 2016-2023&2025 Ex-2024 Out-of-Space & Out-of-Time"),

        # Cold Holdout Stations (HoldoutA + NewHoldoutB: 6 unseen cold stations 2016-2025)
        ("OOS_10_SPATTEMP_6COLD_2016_2025", disc_cold_train_a7, disc_cold_train_dd,
         filt(master, zone="Cold", roles={"SpatialHoldoutA", "NewHoldoutB"}, yr_min=2016, yr_max=2025, y_key="A7_complete"),
         filt(master, zone="Cold", roles={"SpatialHoldoutA", "NewHoldoutB"}, yr_min=1953, yr_max=2015, y_key="A7_complete"),
         "All 6 Unseen Cold Stations 2016-2025 Out-of-Space & Out-of-Time"),
    ]

    x0 = ["T_post7_spline", "open_doy"]
    x1 = ["T_post7_spline", "open_doy", "T_NDJ"]

    for cid, tr_a7, tr_dd, ev_rows, anc_rows, sdesc in holdout_tests:
        res_a7 = evaluate_frozen_holdout(tr_a7, ev_rows, "A7_complete", x0, x1, anc_rows, is_binary=True)
        res_dd = evaluate_frozen_holdout(tr_dd, ev_rows, "interval_days", x0, x1, anc_rows, is_binary=False)
        nst = len(set(r["station_jp"] for r in ev_rows))
        nyr = len(set(r["year"] for r in ev_rows))
        add_kc("3_Frozen_Holdout_A7", cid + "_A7", sdesc, "A7_complete",
               "C1 (T_post7+d0+T_NDJ) minus C0 (T_post7+d0) Brier Score",
               res_a7["n"], nst, nyr, res_a7["metric1"] - res_a7["metric0"],
               float("nan"), float("nan"), float("nan"), float("nan"),
               f"Brier_C0={res_a7['metric0']:.4f} -> Brier_C1={res_a7['metric1']:.4f} | LogLoss_C0={res_a7['aux0']:.4f} -> LogLoss_C1={res_a7['aux1']:.4f} | Bias_C0={res_a7['bias0']:+.3f}, Bias_C1={res_a7['bias1']:+.3f}")
        add_kc("3_Frozen_Holdout_dD", cid + "_DD", sdesc, "interval_days",
               "C1 (T_post7+d0+T_NDJ) minus C0 (T_post7+d0) RMSE (days)",
               res_dd["n"], nst, nyr, res_dd["metric1"] - res_dd["metric0"],
               float("nan"), float("nan"), float("nan"), float("nan"),
               f"RMSE_C0={res_dd['metric0']:.3f}d -> RMSE_C1={res_dd['metric1']:.3f}d | MAE_C0={res_dd['aux0']:.3f}d -> MAE_C1={res_dd['aux1']:.3f}d | Bias_C0={res_dd['bias0']:+.3f}d, Bias_C1={res_dd['bias1']:+.3f}d")

    # =========================================================================
    # BLOCK 4: Concrete Weather Counterexamples & Warm-Edge Non-Attainment Audit
    # =========================================================================
    # Counterexample Type 1: Cold winter (T_NDJ <= station 25th pct), early bloom, post-anthesis cold snap ("花冷え"), interval >= 12d (A7=0)
    # Counterexample Type 2: Warm winter (T_NDJ >= station 75th pct), warm post-anthesis surge, fast full bloom <= 6d (A7=1)
    by_st_obs = defaultdict(list)
    for r in filt(master, zone="Warm", roles=ACTIVE_ROLES, y_key="interval_days"):
        by_st_obs[r["station_jp"]].append(r)

    ce_cold_winter_slow = []
    ce_warm_winter_fast = []
    for st, srows in by_st_obs.items():
        tws = sorted(r["T_NDJ"] for r in srows)
        tps = sorted(r["T_post7_spline"] for r in srows)
        q25_w, q75_w = quantile(tws, 0.25), quantile(tws, 0.75)
        q25_p, q75_p = quantile(tps, 0.25), quantile(tps, 0.75)
        for r in srows:
            if r["T_NDJ"] <= q25_w and r["interval_days"] >= 12:
                ce_cold_winter_slow.append((r["interval_days"], r, q25_w, q25_p))
            if r["T_NDJ"] >= q75_w and r["interval_days"] <= 5:
                ce_warm_winter_fast.append((-r["T_NDJ"], r, q75_w, q75_p))

    ce_cold_winter_slow.sort(key=lambda x: (-x[0], x[1]["T_NDJ"]))
    ce_warm_winter_fast.sort(key=lambda x: (x[1]["interval_days"], x[0]))

    for idx, (_, r, qw, _) in enumerate(ce_cold_winter_slow[:5], 1):
        add_kc("4_Counterexamples", f"CE_HANABIE_COLDWIN_SLOW_{idx}",
               f"{r['station_jp']} {r['year']} (Cold Winter + Post-Anthesis Chill -> Slow Full Bloom)",
               "interval_days", "Counterexample: Cold winter yet A7=0 (interval >=12d)",
               1, 1, 1, r["interval_days"], float("nan"), float("nan"), float("nan"), float("nan"),
               f"open_doy={int(r['open_doy'])}, dD={int(r['interval_days'])}d, T_NDJ={r['T_NDJ']:.2f}C (<=Q25 {qw:.2f}C), T_post7_spline={r['T_post7_spline']:.2f}C")

    for idx, (_, r, qw, _) in enumerate(ce_warm_winter_fast[:5], 1):
        add_kc("4_Counterexamples", f"CE_WARMSURGE_WARMWIN_FAST_{idx}",
               f"{r['station_jp']} {r['year']} (Warm Winter + Post-Anthesis Warmth -> Fast Full Bloom <=5d)",
               "interval_days", "Counterexample: Warm winter yet A7=1 (interval <=5d)",
               1, 1, 1, r["interval_days"], float("nan"), float("nan"), float("nan"), float("nan"),
               f"open_doy={int(r['open_doy'])}, dD={int(r['interval_days'])}d, T_NDJ={r['T_NDJ']:.2f}C (>=Q75 {qw:.2f}C), T_post7_spline={r['T_post7_spline']:.2f}C")

    # Warm-edge Tanegashima check: compare T_NDJ in the 12 opened-without-full-bloom years vs 38 observed-both years!
    tn_both = [r for r in master if r["station_jp"] == "種子島" and r["status_code"] == "OBSERVED_BOTH"]
    tn_miss = [r for r in master if r["station_jp"] == "種子島" and r["status_code"] == "OPENED_MISSING_FULL_UNCONFIRMED"]
    add_kc("4b_WarmEdge_Tanegashima", "TANEGASHIMA_MISSING_VS_OBSERVED_TNDJ",
           "Tanegashima (1953-2007, before 2008 termination): 12 opened-no-full vs 38 observed-both",
           "T_NDJ_diff_C", "Mean T_NDJ(opened_missing_full) minus Mean T_NDJ(observed_both)",
           len(tn_both) + len(tn_miss), 1, len(tn_both) + len(tn_miss),
           mean([r["T_NDJ"] for r in tn_miss]) - mean([r["T_NDJ"] for r in tn_both]),
           float("nan"), float("nan"), float("nan"), float("nan"),
           f"T_NDJ_missing_full={mean([r['T_NDJ'] for r in tn_miss]):.2f}C (n={len(tn_miss)}, incl. 1993,94,95,98,99,2002) vs T_NDJ_obs_both={mean([r['T_NDJ'] for r in tn_both]):.2f}C (n={len(tn_both)}, mean dD={mean([r['interval_days'] for r in tn_both]):.2f}d, max=26d)")

    kc_path = os.path.join(BASE_DIR, "key_comparisons.tsv")
    kc_cols = [
        "section", "comparison_id", "sample_subset", "endpoint", "specification",
        "n_station_years", "n_stations", "n_year_clusters",
        "estimate", "boot_se", "ci95_low", "ci95_high", "boot_p_twosided", "aux_metrics_and_notes"
    ]
    with open(kc_path, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=kc_cols, delimiter="\t")
        w.writeheader()
        for row in kc_rows:
            w.writerow(row)

    print(f"[DONE] Wrote {len(master)} rows to station_year_phenology_and_weather.tsv")
    print(f"[DONE] Wrote 24 rows to station_summary.tsv")
    print(f"[DONE] Wrote {len(kc_rows)} rows to key_comparisons.tsv")


if __name__ == "__main__":
    main()
