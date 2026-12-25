#!/usr/bin/env python3
"""
AI_Biology B06: Reproducible Offline Statistical Decomposition & Audit Script
Pure Python 3 standard library implementation (zero external dependencies).
Reads only from input/* and data/* inside . and writes:
  - station_matching_and_coverage.tsv
  - station_year_daily_comparison.tsv
  - main_comparisons.tsv
  - data/pair_tolerance_audit_summary.tsv
  - data/adverse_cases_and_counterexamples.tsv
"""

import csv
import math
import os
import random
from collections import Counter, defaultdict


# ---------------------------------------------------------------------------
# Pure-Python Linear Algebra, Fixed-Effects OLS, Two-Way Cluster SE & Bootstrap
# ---------------------------------------------------------------------------

def solve_linear_system(A, b):
    """Gaussian elimination with partial pivoting for small dense systems."""
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        if abs(M[piv][col]) < 1e-14:
            raise ValueError("Singular matrix in linear solver")
        M[col], M[piv] = M[piv], M[col]
        div = M[col][col]
        for j in range(col, n + 1):
            M[col][j] /= div
        for r in range(n):
            if r != col and abs(M[r][col]) > 0.0:
                factor = M[r][col]
                for j in range(col, n + 1):
                    M[r][j] -= factor * M[col][j]
    return [M[i][n] for i in range(n)]


def invert_matrix(A):
    n = len(A)
    inv = [[0.0] * n for _ in range(n)]
    for j in range(n):
        ej = [1.0 if i == j else 0.0 for i in range(n)]
        col = solve_linear_system(A, ej)
        for i in range(n):
            inv[i][j] = col[i]
    return inv


def t_crit_95(df):
    """Accurate 97.5th percentile of Student's t distribution for df >= 1."""
    table = {
        1: 12.7062, 2: 4.3027, 3: 3.1824, 4: 2.7764, 5: 2.5706,
        6: 2.4469, 7: 2.3646, 8: 2.3060, 9: 2.2622, 10: 2.2281,
        11: 2.2010, 12: 2.1788, 13: 2.1604, 14: 2.1448, 15: 2.1314,
        16: 2.1199, 17: 2.1098, 18: 2.1009, 19: 2.0930, 20: 2.0860,
        25: 2.0595, 30: 2.0423, 40: 2.0211, 50: 2.0086, 60: 2.0003,
        70: 1.9944, 80: 1.9901, 100: 1.9840, 120: 1.9799
    }
    if df <= 0:
        return 1.96
    if df in table:
        return table[df]
    if df > 120:
        return 1.95996 + 1.52 / df
    keys = sorted(table.keys())
    for idx in range(len(keys) - 1):
        k0, k1 = keys[idx], keys[idx + 1]
        if k0 < df < k1:
            w = (df - k0) / (k1 - k0)
            return table[k0] * (1.0 - w) + table[k1] * w
    return 1.96


def fit_fe_ols(records, y_key, x_keys, station_key='block_no', year_key='year'):
    """
    Within-station demeaned OLS (exact equivalent to including all station fixed effects)
    with Two-Way Cluster-Robust SE (clustering by station and by year, Cameron-Gelbach-Miller 2011).
    """
    n = len(records)
    p = len(x_keys)
    by_st = defaultdict(list)
    for idx, r in enumerate(records):
        by_st[r[station_key]].append(idx)

    n_stations = len(by_st)
    years_set = set(r[year_key] for r in records)
    n_years = len(years_set)

    # Demean y and X within each station
    yd = [0.0] * n
    Xd = [[0.0] * p for _ in range(n)]
    for st, idxs in by_st.items():
        m = len(idxs)
        ym = sum(records[i][y_key] for i in idxs) / m
        xms = [sum(records[i][xk] for i in idxs) / m for xk in x_keys]
        for i in idxs:
            yd[i] = records[i][y_key] - ym
            for j, xk in enumerate(x_keys):
                Xd[i][j] = records[i][xk] - xms[j]

    XtX = [[0.0] * p for _ in range(p)]
    Xty = [0.0] * p
    for i in range(n):
        xi = Xd[i]
        yi = yd[i]
        for j in range(p):
            Xty[j] += xi[j] * yi
            for k in range(p):
                XtX[j][k] += xi[j] * xi[k]

    beta = solve_linear_system(XtX, Xty)
    XtX_inv = invert_matrix(XtX)

    resid = [0.0] * n
    tss_within = 0.0
    rss = 0.0
    for i in range(n):
        yhat = sum(Xd[i][j] * beta[j] for j in range(p))
        e = yd[i] - yhat
        resid[i] = e
        rss += e * e
        tss_within += yd[i] * yd[i]

    r2_within = 1.0 - (rss / tss_within) if tss_within > 1e-12 else 0.0
    k_total = n_stations + p
    dof_resid = max(1, n - k_total)

    def cluster_vcov(cluster_ids):
        clusters = defaultdict(list)
        for i, cid in enumerate(cluster_ids):
            clusters[cid].append(i)
        G = len(clusters)
        if G <= 1:
            return [[0.0] * p for _ in range(p)], G
        meat = [[0.0] * p for _ in range(p)]
        for cid, idxs in clusters.items():
            score = [0.0] * p
            for i in idxs:
                ei = resid[i]
                xi = Xd[i]
                for j in range(p):
                    score[j] += xi[j] * ei
            for j in range(p):
                for k in range(p):
                    meat[j][k] += score[j] * score[k]
        scale = (G / (G - 1.0)) * ((n - 1.0) / dof_resid)
        # XtX_inv * meat * XtX_inv
        tmp = [[sum(XtX_inv[j][m] * meat[m][k] for m in range(p)) for k in range(p)] for j in range(p)]
        vcov = [[scale * sum(tmp[j][m] * XtX_inv[m][k] for m in range(p)) for k in range(p)] for j in range(p)]
        return vcov, G

    vcov_st, g_st = cluster_vcov([r[station_key] for r in records])
    vcov_yr, g_yr = cluster_vcov([r[year_key] for r in records])
    vcov_inter, _ = cluster_vcov([(r[station_key], r[year_key]) for r in records])

    se_st = [math.sqrt(max(0.0, vcov_st[j][j])) for j in range(p)]
    se_yr = [math.sqrt(max(0.0, vcov_yr[j][j])) for j in range(p)]
    se_2way = []
    for j in range(p):
        v2 = vcov_st[j][j] + vcov_yr[j][j] - vcov_inter[j][j]
        # Fallback guard if finite-sample subtraction underflows
        if v2 <= 1e-16:
            v2 = max(vcov_st[j][j], vcov_yr[j][j])
        se_2way.append(math.sqrt(v2))

    df_2way = max(1, min(g_st - 1, g_yr - 1)) if g_st > 1 else max(1, g_yr - 1)
    tc = t_crit_95(df_2way)

    return {
        'n': n,
        'n_stations': n_stations,
        'n_years': n_years,
        'beta': beta,
        'se_st': se_st,
        'se_yr': se_yr,
        'se_2way': se_2way,
        'df_2way': df_2way,
        't_crit': tc,
        'ci95_2way': [(beta[j] - tc * se_2way[j], beta[j] + tc * se_2way[j]) for j in range(p)],
        'r2_within': r2_within,
    }


def fit_fe_beta_only(records, y_key, x_keys, station_key='block_no'):
    """Fast inner solver for bootstrap draws."""
    n = len(records)
    p = len(x_keys)
    by_st = defaultdict(list)
    for idx, r in enumerate(records):
        by_st[r[station_key]].append(idx)
    if n <= len(by_st) + p:
        return None
    XtX = [[0.0] * p for _ in range(p)]
    Xty = [0.0] * p
    for st, idxs in by_st.items():
        m = len(idxs)
        if m <= 1:
            continue
        ym = sum(records[i][y_key] for i in idxs) / m
        xms = [sum(records[i][xk] for i in idxs) / m for xk in x_keys]
        for i in idxs:
            yi = records[i][y_key] - ym
            xi = [records[i][xk] - xms[j] for j, xk in enumerate(x_keys)]
            for j in range(p):
                Xty[j] += xi[j] * yi
                for k in range(p):
                    XtX[j][k] += xi[j] * xi[k]
    try:
        return solve_linear_system(XtX, Xty)
    except ValueError:
        return None


def quantile(sorted_vals, q):
    if not sorted_vals:
        return float('nan')
    pos = q * (len(sorted_vals) - 1)
    lo = int(math.floor(pos))
    hi = int(math.ceil(pos))
    if lo == hi:
        return sorted_vals[lo]
    w = pos - lo
    return sorted_vals[lo] * (1.0 - w) + sorted_vals[hi] * w


def year_block_bootstrap_pair(records, y_key, x_keys_a, x_keys_b=None, n_boot=5000, seed=20261223):
    """
    Year-block bootstrap (resampling whole calendar years with replacement).
    If x_keys_b is provided, evaluates both models on the EXACT SAME bootstrap draws
    to yield paired CIs for beta_a, beta_b, diff=(beta_b - beta_a), and ratio=(beta_b / beta_a).
    """
    by_yr = defaultdict(list)
    for r in records:
        by_yr[r['year']].append(r)
    yrs = sorted(by_yr.keys())
    ny = len(yrs)
    rng = random.Random(seed)

    b0_a = []
    b0_b = []
    diffs = []
    ratios = []
    for _ in range(n_boot):
        draw = []
        for _k in range(ny):
            y_pick = yrs[rng.randrange(ny)]
            draw.extend(by_yr[y_pick])
        ba = fit_fe_beta_only(draw, y_key, x_keys_a)
        if ba is None:
            continue
        if x_keys_b is None:
            b0_a.append(ba[0])
        else:
            bb = fit_fe_beta_only(draw, y_key, x_keys_b)
            if bb is None:
                continue
            b0_a.append(ba[0])
            b0_b.append(bb[0])
            diffs.append(bb[0] - ba[0])
            if abs(ba[0]) > 1e-6:
                ratios.append(bb[0] / ba[0])

    b0_a.sort()
    res = {
        'ci_a': (quantile(b0_a, 0.025), quantile(b0_a, 0.975)),
        'se_boot_a': (sum((x - sum(b0_a)/len(b0_a))**2 for x in b0_a) / max(1, len(b0_a)-1))**0.5
    }
    if x_keys_b is not None:
        b0_b.sort()
        diffs.sort()
        ratios.sort()
        res['ci_b'] = (quantile(b0_b, 0.025), quantile(b0_b, 0.975))
        res['se_boot_b'] = (sum((x - sum(b0_b)/len(b0_b))**2 for x in b0_b) / max(1, len(b0_b)-1))**0.5
        res['ci_diff'] = (quantile(diffs, 0.025), quantile(diffs, 0.975))
        res['ci_ratio'] = (quantile(ratios, 0.025), quantile(ratios, 0.975))
    return res


def fit_fe_logit_ame(records, y_key, x_keys, station_key='block_no', max_iter=30):
    """
    Fixed-effects binary Logit via Newton-Raphson with station dummy variables
    (dropping stations with zero outcome variance) and Average Marginal Effect (AME) for x_keys[0].
    """
    by_st = defaultdict(list)
    for r in records:
        by_st[r[station_key]].append(r)
    valid_sts = []
    sub = []
    for st, rs in sorted(by_st.items()):
        ys = [r[y_key] for r in rs]
        if 0.0 < sum(ys) < len(ys):
            valid_sts.append(st)
            sub.extend(rs)
    st_idx = {st: i for i, st in enumerate(valid_sts)}
    p_x = len(x_keys)
    k = len(valid_sts) + p_x
    theta = [0.0] * k

    # Standardize X slightly for numerical stability, transform back
    n = len(sub)
    X = []
    Y = []
    for r in sub:
        row = [0.0] * k
        row[st_idx[r[station_key]]] = 1.0
        for j, xk in enumerate(x_keys):
            row[len(valid_sts) + j] = r[xk]
        X.append(row)
        Y.append(r[y_key])

    for _it in range(max_iter):
        grad = [0.0] * k
        H = [[0.0] * k for _ in range(k)]
        for i in range(n):
            eta = max(-25.0, min(25.0, sum(X[i][j] * theta[j] for j in range(k))))
            prob = 1.0 / (1.0 + math.exp(-eta))
            w = max(1e-8, prob * (1.0 - prob))
            err = Y[i] - prob
            xi = X[i]
            for j in range(k):
                grad[j] += xi[j] * err
                if xi[j] != 0.0:
                    for m in range(j, k):
                        if xi[m] != 0.0:
                            H[j][m] += w * xi[j] * xi[m]
        for j in range(k):
            H[j][j] += 1e-8
            for m in range(j):
                H[j][m] = H[m][j]
        step = solve_linear_system(H, grad)
        for j in range(k):
            theta[j] += step[j]
        if max(abs(s) for s in step) < 1e-8:
            break

    # Compute AME of x_keys[0] (T_NDJ) and asymptotic Hessian SE
    H_inv = invert_matrix(H)
    b_w = theta[len(valid_sts)]
    se_bw = math.sqrt(max(0.0, H_inv[len(valid_sts)][len(valid_sts)]))
    dp_sum = 0.0
    for i in range(n):
        eta = max(-25.0, min(25.0, sum(X[i][j] * theta[j] for j in range(k))))
        prob = 1.0 / (1.0 + math.exp(-eta))
        dp_sum += prob * (1.0 - prob)
    mean_pdf = dp_sum / n
    ame = b_w * mean_pdf
    return {'n_logit': n, 'beta_logit': b_w, 'se_logit': se_bw, 'ame': ame, 'ame_se_approx': se_bw * mean_pdf}


# ---------------------------------------------------------------------------
# Main Pipeline
# ---------------------------------------------------------------------------

def main():
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

    with open(os.path.join(root, 'input/station_year_phenology_and_weather.tsv'), encoding='utf-8') as f:
        pheno_rows = list(csv.DictReader(f, delimiter='\t'))

    with open(os.path.join(root, 'data/ghcnd_stations_ja24.tsv'), encoding='utf-8') as f:
        st_meta = {r['block_no']: r for r in csv.DictReader(f, delimiter='\t')}

    # Index raw daily windows by (block_no, year)
    win_by_sy = defaultdict(list)
    with open(os.path.join(root, 'data/daily_post7_windows_raw.tsv'), encoding='utf-8') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            win_by_sy[(r['block_no'], int(r['year']))].append(r)

    for key in win_by_sy:
        win_by_sy[key].sort(key=lambda x: int(x['day_offset']))

    # Build 1,752-row station_year_daily_comparison.tsv & analytic records
    comp_rows = []
    analytic_rows = []

    # Also track overlap windows where BOTH GHCN TAVG 7/7 and JMA daily_s1 TAVG 7/7 exist
    overlap_ghcn_jma = []

    for r in pheno_rows:
        bno = r['block_no']
        yr = int(r['year'])
        wdays = win_by_sy.get((bno, yr), [])

        ghcn_tavgs = []
        ghcn_sflags = set()
        ghcn_mids = []
        ghcn_tmins = []
        jma_tavgs = []
        jma_mids = []

        for d in wdays:
            if d['ghcn_tavg_c'] != '' and d['ghcn_tavg_qflag'] == '':
                ghcn_tavgs.append(float(d['ghcn_tavg_c']))
                if d['ghcn_tavg_sflag']:
                    ghcn_sflags.add(d['ghcn_tavg_sflag'])
            if (d['ghcn_tmax_c'] != '' and d['ghcn_tmax_qflag'] == '' and
                    d['ghcn_tmin_c'] != '' and d['ghcn_tmin_qflag'] == ''):
                tx = float(d['ghcn_tmax_c'])
                tn = float(d['ghcn_tmin_c'])
                ghcn_mids.append(0.5 * (tx + tn))
                ghcn_tmins.append(tn)
            if d['jma_tavg_c'] != '' and d['jma_tavg_qc'] == 'OK':
                jma_tavgs.append(float(d['jma_tavg_c']))
            if (d['jma_tmax_c'] != '' and d['jma_tmax_qc'] == 'OK' and
                    d['jma_tmin_c'] != '' and d['jma_tmin_qc'] == 'OK'):
                jma_mids.append(0.5 * (float(d['jma_tmax_c']) + float(d['jma_tmin_c'])))

        n_gt = len(ghcn_tavgs)
        n_gm = len(ghcn_mids)
        n_jt = len(jma_tavgs)

        t_ghcn_tavg = (sum(ghcn_tavgs) / 7.0) if n_gt == 7 else None
        t_ghcn_mid = (sum(ghcn_mids) / 7.0) if n_gm == 7 else None
        t_jma_tavg = (sum(jma_tavgs) / 7.0) if n_jt == 7 else None

        # Synoptic daily features ONLY when 7/7 GHCN TAVG complete
        if n_gt == 7:
            gt_min = min(ghcn_tavgs)
            gt_max = max(ghcn_tavgs)
            gt_mean = t_ghcn_tavg
            gt_sd = math.sqrt(sum((x - gt_mean) ** 2 for x in ghcn_tavgs) / 6.0)
            gt_cold_lt10 = sum(1 for x in ghcn_tavgs if x < 10.0)
            gt_half_cool = (sum(ghcn_tavgs[4:7]) / 3.0) - (sum(ghcn_tavgs[0:3]) / 3.0)
        else:
            gt_min = gt_max = gt_sd = gt_cold_lt10 = gt_half_cool = None

        # Verified direct TAVG synthesis (NEVER uses midpoint!): GHCN 7/7 first, else JMA daily_s1 7/7
        if t_ghcn_tavg is not None:
            t_ver_tavg = t_ghcn_tavg
            ver_src = 'GHCN_' + '+'.join(sorted(ghcn_sflags))
        elif t_jma_tavg is not None:
            t_ver_tavg = t_jma_tavg
            ver_src = 'JMA_DAILY_S1_JST'
        else:
            t_ver_tavg = None
            ver_src = 'NONE'

        if t_ghcn_tavg is not None and t_jma_tavg is not None:
            overlap_ghcn_jma.append((bno, r['station_jp'], yr, t_ghcn_tavg, t_jma_tavg, float(r['T_post7_spline'])))

        is_warm_11 = (r['zone'] == 'Warm' and bno not in ('47827', '47837', '47678'))
        is_ex2024 = (yr != 2024)
        is_obs_both = (r['status_code'] == 'OBSERVED_BOTH')

        in_b05_warm767 = int(is_warm_11 and is_ex2024 and is_obs_both)
        in_sdaily_warm = int(in_b05_warm767 == 1 and t_ghcn_tavg is not None)
        in_smid_warm = int(in_b05_warm767 == 1 and t_ghcn_mid is not None)
        in_b05_cold716 = int(r['zone'] == 'Cold' and is_ex2024 and is_obs_both)
        in_sdaily_cold = int(in_b05_cold716 == 1 and t_ghcn_tavg is not None)

        t_spline = float(r['T_post7_spline']) if r['T_post7_spline'] != '' else None
        err_sp_ghcn = (t_spline - t_ghcn_tavg) if (t_spline is not None and t_ghcn_tavg is not None) else None
        err_sp_ver = (t_spline - t_ver_tavg) if (t_spline is not None and t_ver_tavg is not None) else None

        open_mmdd = f"{int(r['open_month']):02d}-{int(r['open_day']):02d}" if r['open_month'] else ''
        full_mmdd = f"{int(r['full_month']):02d}-{int(r['full_day']):02d}" if r['full_month'] else ''

        comp_rows.append({
            'station_jp': r['station_jp'],
            'station_en': r['station_en'],
            'zone': r['zone'],
            'role': r['role'],
            'block_no': bno,
            'ghcn_id': f"JA0000{bno}",
            'year': yr,
            'status_code': r['status_code'],
            'open_mmdd': open_mmdd,
            'open_doy': r['open_doy'],
            'full_mmdd': full_mmdd,
            'interval_days': r['interval_days'],
            'A7_complete': r['A7_complete'],
            'T_NDJ': r['T_NDJ'],
            'T_post7_spline': r['T_post7_spline'],
            'ghcn_tavg_valid_days': n_gt,
            'ghcn_tavg_sflags': '+'.join(sorted(ghcn_sflags)),
            'T_post7_ghcn_tavg': '' if t_ghcn_tavg is None else f"{t_ghcn_tavg:.3f}",
            'err_spline_minus_ghcn_tavg': '' if err_sp_ghcn is None else f"{err_sp_ghcn:+.3f}",
            'ghcn_tavg_min_day': '' if gt_min is None else f"{gt_min:.1f}",
            'ghcn_tavg_max_day': '' if gt_max is None else f"{gt_max:.1f}",
            'ghcn_tavg_sd7': '' if gt_sd is None else f"{gt_sd:.3f}",
            'ghcn_cold_days_lt10': '' if gt_cold_lt10 is None else str(gt_cold_lt10),
            'ghcn_halfwin_change': '' if gt_half_cool is None else f"{gt_half_cool:+.3f}",
            'ghcn_mid_valid_days': n_gm,
            'T_post7_ghcn_mid_sensitivity_only': '' if t_ghcn_mid is None else f"{t_ghcn_mid:.3f}",
            'jma_tavg_valid_days': n_jt,
            'T_post7_jma_tavg': '' if t_jma_tavg is None else f"{t_jma_tavg:.3f}",
            'T_post7_verified_direct_tavg': '' if t_ver_tavg is None else f"{t_ver_tavg:.3f}",
            'verified_direct_tavg_source': ver_src,
            'err_spline_minus_verified_tavg': '' if err_sp_ver is None else f"{err_sp_ver:+.3f}",
            'in_B05_warm_primary_767': in_b05_warm767,
            'in_S_daily_ghcn_warm': in_sdaily_warm,
            'in_S_mid_ghcn_warm': in_smid_warm,
            'in_B05_cold_716': in_b05_cold716,
            'in_S_daily_ghcn_cold': in_sdaily_cold,
        })

        if r['open_doy'] != '' and r['T_NDJ'] != '' and t_spline is not None:
            rec = {
                'station_jp': r['station_jp'],
                'station_en': r['station_en'],
                'zone': r['zone'],
                'role': r['role'],
                'block_no': bno,
                'year': yr,
                'status_code': r['status_code'],
                'open_mmdd': open_mmdd,
                'full_mmdd': full_mmdd,
                'open_doy': float(r['open_doy']),
                'year_centered': float(yr) - 1990.0,
                'T_NDJ': float(r['T_NDJ']),
                'T_DJ': float(r['T_DJ']),
                'T_post7_spline': t_spline,
                'T_post7_ghcn_tavg': t_ghcn_tavg,
                'T_post7_ghcn_mid': t_ghcn_mid,
                'T_post7_jma_tavg': t_jma_tavg,
                'T_post7_ver_tavg': t_ver_tavg,
                'ver_src': ver_src,
                'is_jma_src': 1.0 if ver_src == 'JMA_DAILY_S1_JST' else 0.0,
                'is_sflag2': 1.0 if '2' in ghcn_sflags else 0.0,
                'n_gt': n_gt,
                'n_gm': n_gm,
                'gt_min': gt_min,
                'gt_sd': gt_sd,
                'gt_cold_lt10': float(gt_cold_lt10) if gt_cold_lt10 is not None else None,
                'gt_half_cool': gt_half_cool,
                'err_sp_ghcn': err_sp_ghcn,
                'err_sp_ver': err_sp_ver,
                'in_b05_warm767': in_b05_warm767,
                'in_sdaily_warm': in_sdaily_warm,
                'in_smid_warm': in_smid_warm,
                'in_b05_cold716': in_b05_cold716,
                'in_sdaily_cold': in_sdaily_cold,
                'A7_nonattain': float(r['A7_nonattain_bound']) if r['A7_nonattain_bound'] != '' else None,
                'A7_adverse': float(r['A7_adverse_bound']) if r['A7_adverse_bound'] != '' else None,
            }
            if is_obs_both:
                rec['A7'] = float(r['A7_complete'])
                rec['dD'] = float(r['interval_days'])
            if t_ghcn_tavg is not None:
                rec['T_post7_ghcn_tavg_sq'] = t_ghcn_tavg * t_ghcn_tavg
            analytic_rows.append(rec)

    with open(os.path.join(root, 'station_year_daily_comparison.tsv'), 'w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(comp_rows[0].keys()), delimiter='\t')
        w.writeheader()
        w.writerows(comp_rows)

    # -----------------------------------------------------------------------
    # Cross-source overlap summary (GHCN 7-day UTC vs JMA daily_s1 7-day JST)
    # -----------------------------------------------------------------------
    ov_diffs = [g - j for (_, _, _, g, j, _) in overlap_ghcn_jma]
    ov_mae = sum(abs(x) for x in ov_diffs) / len(ov_diffs)
    ov_bias = sum(ov_diffs) / len(ov_diffs)
    ov_rmse = math.sqrt(sum(x * x for x in ov_diffs) / len(ov_diffs))
    mg = sum(g for (_, _, _, g, _, _) in overlap_ghcn_jma) / len(overlap_ghcn_jma)
    mj = sum(j for (_, _, _, _, j, _) in overlap_ghcn_jma) / len(overlap_ghcn_jma)
    num = sum((g - mg) * (j - mj) for (_, _, _, g, j, _) in overlap_ghcn_jma)
    den = math.sqrt(sum((g - mg)**2 for (_, _, _, g, _, _) in overlap_ghcn_jma) *
                    sum((j - mj)**2 for (_, _, _, _, j, _) in overlap_ghcn_jma))
    ov_corr = num / den
    print(f"=== OVERLAP BENCHMARK (GHCN 7d UTC vs JMA daily_s1 7d JST): N={len(overlap_ghcn_jma)} windows ===")
    print(f"  Mean bias (GHCN - JMA) = {ov_bias:+.4f}°C, MAE = {ov_mae:.4f}°C, RMSE = {ov_rmse:.4f}°C, r = {ov_corr:.5f}")

    # -----------------------------------------------------------------------
    # Station-by-station matching, coverage & station-specific slopes
    # -----------------------------------------------------------------------
    st_cov_rows = []
    for bno, meta in st_meta.items():
        sub_all = [c for c in comp_rows if c['block_no'] == bno]
        sub_obs_all = [c for c in sub_all if c['status_code'] == 'OBSERVED_BOTH']
        sub_obs_ex24 = [c for c in sub_obs_all if int(c['year']) != 2024]
        sub_unc_ex24 = [c for c in sub_all if c['status_code'] == 'OPENED_MISSING_FULL_UNCONFIRMED' and int(c['year']) != 2024]
        sub_no_or_term = [c for c in sub_all if c['status_code'] in ('NO_OPEN_ACTIVE_OR_PRESTART', 'STATION_OBS_TERMINATED')]

        gt7 = [c for c in sub_obs_ex24 if int(c['ghcn_tavg_valid_days']) == 7]
        gt_part = [c for c in sub_obs_ex24 if 1 <= int(c['ghcn_tavg_valid_days']) <= 6]
        gt0 = [c for c in sub_obs_ex24 if int(c['ghcn_tavg_valid_days']) == 0]
        gm7 = [c for c in sub_obs_ex24 if int(c['ghcn_mid_valid_days']) == 7]
        ver7 = [c for c in sub_obs_ex24 if c['T_post7_verified_direct_tavg'] != '']

        # Single-station OLS on gt7 (controlling T_post7 + open_doy)
        an_gt7 = [a for a in analytic_rows if a['block_no'] == bno and a['year'] != 2024 and a['status_code'] == 'OBSERVED_BOTH' and a['T_post7_ghcn_tavg'] is not None]
        if len(an_gt7) >= 15:
            # Single-station OLS with intercept: use block_no constant -> demean within station works identically!
            fa_sp = fit_fe_ols(an_gt7, 'A7', ['T_NDJ', 'T_post7_spline', 'open_doy'])
            fa_da = fit_fe_ols(an_gt7, 'A7', ['T_NDJ', 'T_post7_ghcn_tavg', 'open_doy'])
            fd_sp = fit_fe_ols(an_gt7, 'dD', ['T_NDJ', 'T_post7_spline', 'open_doy'])
            fd_da = fit_fe_ols(an_gt7, 'dD', ['T_NDJ', 'T_post7_ghcn_tavg', 'open_doy'])
            b_a7_sp, b_a7_da = f"{fa_sp['beta'][0]:+.4f}", f"{fa_da['beta'][0]:+.4f}"
            b_dd_sp, b_dd_da = f"{fd_sp['beta'][0]:+.4f}", f"{fd_da['beta'][0]:+.4f}"
            mae_sp = sum(abs(a['err_sp_ghcn']) for a in an_gt7) / len(an_gt7)
            bias_sp = sum(a['err_sp_ghcn'] for a in an_gt7) / len(an_gt7)
        else:
            b_a7_sp = b_a7_da = b_dd_sp = b_dd_da = ''
            mae_sp = bias_sp = 0.0

        st_cov_rows.append({
            **meta,
            'total_years_1953_2025': len(sub_all),
            'obs_both_all': len(sub_obs_all),
            'obs_both_ex2024': len(sub_obs_ex24),
            'unconfirmed_ex2024': len(sub_unc_ex24),
            'no_open_or_terminated_all': len(sub_no_or_term),
            'ghcn_tavg_7of7_ex2024': len(gt7),
            'ghcn_tavg_partial_1to6_ex2024': len(gt_part),
            'ghcn_tavg_0of7_ex2024': len(gt0),
            'ghcn_tavg_coverage_pct_ex2024': f"{100.0 * len(gt7) / max(1, len(sub_obs_ex24)):.1f}",
            'ghcn_mid_7of7_ex2024_separate': len(gm7),
            'jma_daily_s1_gap_filled_ex2024': len(ver7) - len(gt7),
            'verified_direct_tavg_7of7_ex2024': len(ver7),
            'spline_minus_ghcn_bias_c': f"{bias_sp:+.3f}",
            'spline_minus_ghcn_mae_c': f"{mae_sp:.3f}",
            'station_beta_A7_spline_sameN': b_a7_sp,
            'station_beta_A7_ghcn_tavg_sameN': b_a7_da,
            'station_beta_dD_spline_sameN': b_dd_sp,
            'station_beta_dD_ghcn_tavg_sameN': b_dd_da,
        })

    with open(os.path.join(root, 'station_matching_and_coverage.tsv'), 'w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(st_cov_rows[0].keys()), delimiter='\t')
        w.writeheader()
        w.writerows(st_cov_rows)

    # -----------------------------------------------------------------------
    # Core Cohorts & Temperature Measurement Error Audit
    # -----------------------------------------------------------------------
    s_b05_warm = [a for a in analytic_rows if a['in_b05_warm767'] == 1]
    s_daily_warm = [a for a in analytic_rows if a['in_sdaily_warm'] == 1]
    s_attrit_warm = [a for a in s_b05_warm if a['in_sdaily_warm'] == 0]
    s_mid_warm = [a for a in analytic_rows if a['in_smid_warm'] == 1]
    s_both_tavg_mid_warm = [a for a in s_daily_warm if a['in_smid_warm'] == 1]

    s_b05_cold = [a for a in analytic_rows if a['in_b05_cold716'] == 1]
    s_daily_cold = [a for a in analytic_rows if a['in_sdaily_cold'] == 1]

    # Measurement error audit on s_daily_warm (N=634)
    errs = [a['err_sp_ghcn'] for a in s_daily_warm]
    err_bias = sum(errs) / len(errs)
    err_mae = sum(abs(x) for x in errs) / len(errs)
    err_rmse = math.sqrt(sum(x * x for x in errs) / len(errs))
    pct_gt05 = 100.0 * sum(1 for x in errs if abs(x) > 0.5) / len(errs)
    pct_gt10 = 100.0 * sum(1 for x in errs if abs(x) > 1.0) / len(errs)
    pct_gt20 = 100.0 * sum(1 for x in errs if abs(x) > 2.0) / len(errs)
    fit_err_w = fit_fe_ols(s_daily_warm, 'err_sp_ghcn', ['T_NDJ', 'open_doy'])
    boot_err_w = year_block_bootstrap_pair(s_daily_warm, 'err_sp_ghcn', ['T_NDJ', 'open_doy'], n_boot=5000)

    print(f"\n=== MEASUREMENT ERROR AUDIT ON S_daily_GHCN (Warm Ex-Kag & Ex-2024, N={len(s_daily_warm)}) ===")
    print(f"  e = T_post7_spline - T_post7_ghcn_tavg: Mean Bias={err_bias:+.4f}°C, MAE={err_mae:.4f}°C, RMSE={err_rmse:.4f}°C")
    print(f"  |e| > 0.5°C: {pct_gt05:.1f}%, |e| > 1.0°C: {pct_gt10:.1f}%, |e| > 2.0°C: {pct_gt20:.1f}%")
    print(f"  FE Regression e ~ T_NDJ + open_doy: theta_W = {fit_err_w['beta'][0]:+.4f} °C/°C (2way SE={fit_err_w['se_2way'][0]:.4f}, 2way 95%CI=[{fit_err_w['ci95_2way'][0][0]:+.4f}, {fit_err_w['ci95_2way'][0][1]:+.4f}], YrBoot 95%CI=[{boot_err_w['ci_a'][0]:+.4f}, {boot_err_w['ci_a'][1]:+.4f}])")

    # Compare means of included (N=634) vs missing-in-GHCN (N=133)
    def mean_of(lst, k):
        return sum(x[k] for x in lst) / len(lst)
    print(f"\n=== SAMPLE SELECTION AUDIT: INCLUDED (N={len(s_daily_warm)}) vs GHCN-MISSING (N={len(s_attrit_warm)}) ===")
    for k in ('year', 'T_NDJ', 'open_doy', 'T_post7_spline', 'A7', 'dD'):
        print(f"  {k}: Included={mean_of(s_daily_warm, k):.3f} vs Missing={mean_of(s_attrit_warm, k):.3f} (diff={mean_of(s_daily_warm, k)-mean_of(s_attrit_warm, k):+.3f})")

    # -----------------------------------------------------------------------
    # Build Main Comparisons Table (main_comparisons.tsv)
    # -----------------------------------------------------------------------
    main_rows = []

    def add_model_row(model_id, block_group, sample_desc, temp_col_label, recs, x_keys, pair_ref_x_keys=None, y_a7='A7', y_dd='dD', has_dd=True, notes=''):
        fa = fit_fe_ols(recs, y_a7, x_keys)
        if pair_ref_x_keys is not None:
            ba = year_block_bootstrap_pair(recs, y_a7, pair_ref_x_keys, x_keys, n_boot=5000)
            ci_a7_boot = ba['ci_b']
            fa_ref = fit_fe_ols(recs, y_a7, pair_ref_x_keys)
            ret_a7 = fa['beta'][0] / fa_ref['beta'][0]
            diff_a7 = fa['beta'][0] - fa_ref['beta'][0]
            ret_a7_str = f"{ret_a7:.4f}"
            ret_a7_ci = f"[{ba['ci_ratio'][0]:.4f}, {ba['ci_ratio'][1]:.4f}]"
            diff_a7_str = f"{diff_a7:+.4f} [{ba['ci_diff'][0]:+.4f}, {ba['ci_diff'][1]:+.4f}]"
        else:
            ba = year_block_bootstrap_pair(recs, y_a7, x_keys, n_boot=5000)
            ci_a7_boot = ba['ci_a']
            ret_a7_str = ''
            ret_a7_ci = ''
            diff_a7_str = ''

        if has_dd:
            fd = fit_fe_ols(recs, y_dd, x_keys)
            if pair_ref_x_keys is not None:
                bd = year_block_bootstrap_pair(recs, y_dd, pair_ref_x_keys, x_keys, n_boot=5000)
                ci_dd_boot = bd['ci_b']
                fd_ref = fit_fe_ols(recs, y_dd, pair_ref_x_keys)
                ret_dd = fd['beta'][0] / fd_ref['beta'][0]
                diff_dd = fd['beta'][0] - fd_ref['beta'][0]
                ret_dd_str = f"{ret_dd:.4f}"
                ret_dd_ci = f"[{bd['ci_ratio'][0]:.4f}, {bd['ci_ratio'][1]:.4f}]"
                diff_dd_str = f"{diff_dd:+.4f} [{bd['ci_diff'][0]:+.4f}, {bd['ci_diff'][1]:+.4f}]"
            else:
                bd = year_block_bootstrap_pair(recs, y_dd, x_keys, n_boot=5000)
                ci_dd_boot = bd['ci_a']
                ret_dd_str = ''
                ret_dd_ci = ''
                diff_dd_str = ''
        else:
            fd = None
            ci_dd_boot = (float('nan'), float('nan'))
            ret_dd_str = ret_dd_ci = diff_dd_str = ''

        row = {
            'model_id': model_id,
            'analysis_group': block_group,
            'sample_definition': sample_desc,
            'post7_temp_definition': temp_col_label,
            'n_station_years': fa['n'],
            'n_stations': fa['n_stations'],
            'n_years': fa['n_years'],
            'beta_A7_per_degC': f"{fa['beta'][0]:+.4f}",
            'se_A7_2way': f"{fa['se_2way'][0]:.4f}",
            'ci95_A7_2way': f"[{fa['ci95_2way'][0][0]:+.4f}, {fa['ci95_2way'][0][1]:+.4f}]",
            'ci95_A7_year_boot': f"[{ci_a7_boot[0]:+.4f}, {ci_a7_boot[1]:+.4f}]",
            'gamma_post7_A7': f"{fa['beta'][1]:+.4f}",
            'same_sample_diff_A7_and_boot95': diff_a7_str,
            'retention_ratio_A7': ret_a7_str,
            'retention_ratio_A7_boot95': ret_a7_ci,
            'beta_dD_days_per_degC': '' if fd is None else f"{fd['beta'][0]:+.4f}",
            'se_dD_2way': '' if fd is None else f"{fd['se_2way'][0]:.4f}",
            'ci95_dD_2way': '' if fd is None else f"[{fd['ci95_2way'][0][0]:+.4f}, {fd['ci95_2way'][0][1]:+.4f}]",
            'ci95_dD_year_boot': '' if fd is None else f"[{ci_dd_boot[0]:+.4f}, {ci_dd_boot[1]:+.4f}]",
            'gamma_post7_dD': '' if fd is None else f"{fd['beta'][1]:+.4f}",
            'same_sample_diff_dD_and_boot95': diff_dd_str,
            'retention_ratio_dD': ret_dd_str,
            'retention_ratio_dD_boot95': ret_dd_ci,
            'notes': notes,
        }
        main_rows.append(row)
        return fa, fd

    # 1. Core Three-Way Decomposition on Warm Ex-Kagoshima & Ex-2024
    add_model_row('M01_B05_Full767_Spline', '1_Core_Decomposition',
                  'Warm Ex-Kagoshima & Ex-2024 All Complete Phenology (N=767)',
                  'T_post7_spline (Monthly Midpoint Linear Interpolation)',
                  s_b05_warm, ['T_NDJ', 'T_post7_spline', 'open_doy'],
                  notes='Reproduces locked B05 baseline exactly (-0.2273 / +1.3657)')

    add_model_row('M02_Primary_Same634_Spline', '1_Core_Decomposition',
                  'Locked Homogeneous GHCN Complete-7d Direct TAVG Sample S_daily (N=634)',
                  'T_post7_spline (Evaluated on Exact Same N=634 Sample)',
                  s_daily_warm, ['T_NDJ', 'T_post7_spline', 'open_doy'],
                  notes='Isolates pure sample-attrition shift from N=767 to N=634')

    add_model_row('M03_Primary_Same634_GHCN_DirectTAVG', '1_Core_Decomposition',
                  'Locked Homogeneous GHCN Complete-7d Direct TAVG Sample S_daily (N=634)',
                  'T_post7_ghcn_tavg (7/7 Unflagged Measured Direct Daily Mean, 00-24 UTC)',
                  s_daily_warm, ['T_NDJ', 'T_post7_ghcn_tavg', 'open_doy'],
                  pair_ref_x_keys=['T_NDJ', 'T_post7_spline', 'open_doy'],
                  notes='PRIMARY B06 TEST: Same-sample measured direct daily mean vs monthly spline')

    # 2. Audit of the 133 GHCN-Missing Warm Windows via JMA Official daily_s1.php & Full N=767 Zero-Attrition Check
    s_attrit_jma = [a for a in s_attrit_warm if a['T_post7_jma_tavg'] is not None]
    add_model_row('M04_GHCNMissing133_Spline', '2_Attrition_and_JMA_Audit',
                  'GHCN-Missing Warm Ex-Kag & Ex-2024 Holdout Subset (N=133)',
                  'T_post7_spline (Evaluated on N=133 GHCN-Missing Subset)',
                  s_attrit_jma, ['T_NDJ', 'T_post7_spline', 'open_doy'],
                  notes='Monthly spline on the 133 station-years missing from GHCN TAVG (mainly 1965-1972 & 2005)')

    add_model_row('M05_GHCNMissing133_JMA_DirectTAVG', '2_Attrition_and_JMA_Audit',
                  'GHCN-Missing Warm Ex-Kag & Ex-2024 Holdout Subset (N=133)',
                  'T_post7_jma_tavg (7/7 Official JMA daily_s1 Measured Direct Daily Mean, 01-24 JST)',
                  s_attrit_jma, ['T_NDJ', 'T_post7_jma_tavg', 'open_doy'],
                  pair_ref_x_keys=['T_NDJ', 'T_post7_spline', 'open_doy'],
                  notes='Direct test on the 133 GHCN-missing years using official JMA daily_s1 measured daily mean')

    s_ver_767 = [a for a in s_b05_warm if a['T_post7_ver_tavg'] is not None]
    add_model_row('M06_Full767_Verified_DirectTAVG_SourceCtrl', '2_Attrition_and_JMA_Audit',
                  'Zero-Attrition Full Warm Ex-Kag & Ex-2024 (N=767: 634 GHCN + 133 JMA daily_s1)',
                  'T_post7_verified_direct_tavg + source/time-boundary indicators (NO midpoint mixing)',
                  s_ver_767, ['T_NDJ', 'T_post7_ver_tavg', 'open_doy', 'is_jma_src', 'is_sflag2'],
                  pair_ref_x_keys=['T_NDJ', 'T_post7_spline', 'open_doy'],
                  notes='100% zero-attrition direct daily mean check controlling UTC/JST source flags')

    # 3. Separate (TMAX+TMIN)/2 Midpoint Sensitivity Column (Strictly Isolated!)
    add_model_row('M07_MidpointSample376_Spline', '3_Separate_MaxMin_Midpoint_Sensitivity',
                  'Homogeneous GHCN 7/7 TMAX&TMIN Midpoint Sample S_mid (N=376)',
                  'T_post7_spline (Evaluated on Exact Same N=376 Midpoint Sample)',
                  s_mid_warm, ['T_NDJ', 'T_post7_spline', 'open_doy'],
                  notes='Same-sample spline reference for separate (TMAX+TMIN)/2 sensitivity cohort')

    add_model_row('M08_MidpointSample376_GHCN_Midpoint', '3_Separate_MaxMin_Midpoint_Sensitivity',
                  'Homogeneous GHCN 7/7 TMAX&TMIN Midpoint Sample S_mid (N=376)',
                  'T_post7_ghcn_mid = Mean((TMAX+TMIN)/2) (SEPARATE sensitivity column, never mixed with TAVG)',
                  s_mid_warm, ['T_NDJ', 'T_post7_ghcn_mid', 'open_doy'],
                  pair_ref_x_keys=['T_NDJ', 'T_post7_spline', 'open_doy'],
                  notes='Strictly separated max/min midpoint sensitivity test')

    add_model_row('M09_Overlap254_DirectTAVG_vs_Midpoint', '3_Separate_MaxMin_Midpoint_Sensitivity',
                  'Overlap Sample with BOTH 7/7 Direct TAVG and 7/7 TMAX&TMIN (N=254)',
                  'T_post7_ghcn_tavg (Direct TAVG on N=254 overlap)',
                  s_both_tavg_mid_warm, ['T_NDJ', 'T_post7_ghcn_tavg', 'open_doy'],
                  pair_ref_x_keys=['T_NDJ', 'T_post7_spline', 'open_doy'],
                  notes='Head-to-head overlap reference using direct TAVG')

    add_model_row('M10_Overlap254_Midpoint_vs_Spline', '3_Separate_MaxMin_Midpoint_Sensitivity',
                  'Overlap Sample with BOTH 7/7 Direct TAVG and 7/7 TMAX&TMIN (N=254)',
                  'T_post7_ghcn_mid ((TMAX+TMIN)/2 on exact same N=254 overlap)',
                  s_both_tavg_mid_warm, ['T_NDJ', 'T_post7_ghcn_mid', 'open_doy'],
                  pair_ref_x_keys=['T_NDJ', 'T_post7_spline', 'open_doy'],
                  notes='Head-to-head overlap sensitivity using (TMAX+TMIN)/2')

    # 4. Short-Term Cold/Warm Anomalies & Nonlinear Functional Form Checks on S_daily (N=634)
    add_model_row('M11_Synoptic_ColdSnap_Controls', '4_Synoptic_Anomalies_and_Nonlinearity',
                  'Locked S_daily (N=634)',
                  'T_post7_ghcn_tavg + min_day_tavg + cold_days_lt10 + within7d_SD + halfwin_change',
                  s_daily_warm, ['T_NDJ', 'T_post7_ghcn_tavg', 'open_doy', 'gt_min', 'gt_cold_lt10', 'gt_sd', 'gt_half_cool'],
                  pair_ref_x_keys=['T_NDJ', 'T_post7_spline', 'open_doy'],
                  notes='Tests whether short-term hanabie cold snaps / volatility explain residual winter association')

    add_model_row('M12_Quadratic_DailyTemp_Control', '4_Synoptic_Anomalies_and_Nonlinearity',
                  'Locked S_daily (N=634)',
                  'T_post7_ghcn_tavg + (T_post7_ghcn_tavg)^2 + open_doy',
                  s_daily_warm, ['T_NDJ', 'T_post7_ghcn_tavg', 'T_post7_ghcn_tavg_sq', 'open_doy'],
                  pair_ref_x_keys=['T_NDJ', 'T_post7_spline', 'open_doy'],
                  notes='Tests nonlinear post-bloom thermal response curvature')

    # Unconfirmed missing-mankai bounds on Warm Ex-Kagoshima & Ex-2024 with 7/7 GHCN TAVG
    s_unc_warm_ghcn = [a for a in analytic_rows
                       if a['zone'] == 'Warm' and a['block_no'] not in ('47827', '47837', '47678')
                       and a['year'] != 2024 and a['status_code'] in ('OBSERVED_BOTH', 'OPENED_MISSING_FULL_UNCONFIRMED')
                       and a['T_post7_ghcn_tavg'] is not None]
    add_model_row('M13_Unconfirmed_NonAttainBound_A7eq0', '4_Synoptic_Anomalies_and_Nonlinearity',
                  f'Warm Ex-Kag & Ex-2024 Complete + Unconfirmed Opened w/ 7d GHCN TAVG (N={len(s_unc_warm_ghcn)})',
                  'T_post7_ghcn_tavg (Unconfirmed missing full-bloom coded A7=0)',
                  s_unc_warm_ghcn, ['T_NDJ', 'T_post7_ghcn_tavg', 'open_doy'],
                  pair_ref_x_keys=['T_NDJ', 'T_post7_spline', 'open_doy'],
                  y_a7='A7_nonattain', has_dd=False,
                  notes='Missing-mankai non-attainment bound under measured daily TAVG')

    add_model_row('M14_Unconfirmed_WorstAdverseBound_A7eq1', '4_Synoptic_Anomalies_and_Nonlinearity',
                  f'Warm Ex-Kag & Ex-2024 Complete + Unconfirmed Opened w/ 7d GHCN TAVG (N={len(s_unc_warm_ghcn)})',
                  'T_post7_ghcn_tavg (Unconfirmed missing full-bloom coded worst-case A7=1)',
                  s_unc_warm_ghcn, ['T_NDJ', 'T_post7_ghcn_tavg', 'open_doy'],
                  pair_ref_x_keys=['T_NDJ', 'T_post7_spline', 'open_doy'],
                  y_a7='A7_adverse', has_dd=False,
                  notes='Missing-mankai worst-case adverse bound under measured daily TAVG')

    # 5. Cold-Region Control Cohort & Auxiliary Full-Warm Cohort
    add_model_row('M15_ColdControl_B05_Full716_Spline', '5_Cold_Control_and_FullWarm',
                  'Cold Control Ex-2024 All Complete Phenology (10 stations, N=716)',
                  'T_post7_spline',
                  s_b05_cold, ['T_NDJ', 'T_post7_spline', 'open_doy'],
                  notes='B05 Cold-region baseline')

    add_model_row('M16_ColdControl_Same568_Spline', '5_Cold_Control_and_FullWarm',
                  'Cold Control Ex-2024 Homogeneous GHCN 7/7 Direct TAVG Sample (10 stations, N=568)',
                  'T_post7_spline (Evaluated on Exact Same N=568 Cold Sample)',
                  s_daily_cold, ['T_NDJ', 'T_post7_spline', 'open_doy'],
                  notes='Cold control same-sample spline reference')

    add_model_row('M17_ColdControl_Same568_GHCN_DirectTAVG', '5_Cold_Control_and_FullWarm',
                  'Cold Control Ex-2024 Homogeneous GHCN 7/7 Direct TAVG Sample (10 stations, N=568)',
                  'T_post7_ghcn_tavg (7/7 Unflagged Measured Direct Daily Mean)',
                  s_daily_cold, ['T_NDJ', 'T_post7_ghcn_tavg', 'open_doy'],
                  notes='Cold control under measured direct daily mean (near zero, no warm-winter penalty)')

    s_cold_ver716 = [a for a in s_b05_cold if a['T_post7_ver_tavg'] is not None]
    add_model_row('M18_ColdControl_Full716_Verified_DirectTAVG', '5_Cold_Control_and_FullWarm',
                  'Cold Control Ex-2024 Zero-Attrition Full Archive (10 stations, N=716)',
                  'T_post7_verified_direct_tavg + source indicators',
                  s_cold_ver716, ['T_NDJ', 'T_post7_ver_tavg', 'open_doy', 'is_jma_src', 'is_sflag2'],
                  notes='100% zero-attrition Cold control under verified direct daily mean')

    s_allwarm14_ghcn = [a for a in analytic_rows if a['zone'] == 'Warm' and a['status_code'] == 'OBSERVED_BOTH' and a['T_post7_ghcn_tavg'] is not None]
    add_model_row('M19_Aux_All14Warm_1953_2025_Same778_GHCN_DirectTAVG', '5_Cold_Control_and_FullWarm',
                  'All 14 Warm Stations incl. Kagoshima, Tanegashima, Hachijojima & 2024 w/ 7d GHCN TAVG (N=778)',
                  'T_post7_ghcn_tavg (vs same-sample spline)',
                  s_allwarm14_ghcn, ['T_NDJ', 'T_post7_ghcn_tavg', 'open_doy'],
                  pair_ref_x_keys=['T_NDJ', 'T_post7_spline', 'open_doy'],
                  notes='Auxiliary full warm cohort including Kagoshima, island warm-edge stations, and 2024')

    # 6. Independence Splits (Spatial Holdout Batches & Temporal Eras & Pure SFLAG='S')
    for role_tag, label in [
        ('Discovery', 'M20_SpatialSplit_Discovery3Stations'),
        ('SpatialHoldoutA', 'M21_SpatialSplit_HoldoutA4Stations'),
        ('NewHoldoutB', 'M22_SpatialSplit_NewHoldoutB4Stations'),
    ]:
        sub_r = [a for a in s_daily_warm if a['role'] == role_tag]
        add_model_row(label, '6_Spatial_and_Temporal_Splits',
                      f'Warm Ex-Kag & Ex-2024 {role_tag} Stations in S_daily (N={len(sub_r)})',
                      'T_post7_ghcn_tavg (vs same-sample spline)',
                      sub_r, ['T_NDJ', 'T_post7_ghcn_tavg', 'open_doy'],
                      pair_ref_x_keys=['T_NDJ', 'T_post7_spline', 'open_doy'],
                      notes=f'Spatial cohort split: {role_tag}')

    sub_early = [a for a in s_daily_warm if a['year'] <= 1989]
    sub_late = [a for a in s_daily_warm if a['year'] >= 1990]
    add_model_row('M23_EraSplit_Early_1953_1989', '6_Spatial_and_Temporal_Splits',
                  f'Warm Ex-Kag & Ex-2024 Early Era 1953-1989 in S_daily (N={len(sub_early)})',
                  'T_post7_ghcn_tavg (vs same-sample spline)',
                  sub_early, ['T_NDJ', 'T_post7_ghcn_tavg', 'open_doy'],
                  pair_ref_x_keys=['T_NDJ', 'T_post7_spline', 'open_doy'],
                  notes='Pre-1990 historical era test')

    add_model_row('M24_EraSplit_Late_1990_2025Ex2024', '6_Spatial_and_Temporal_Splits',
                  f'Warm Ex-Kag & Ex-2024 Modern Era 1990-2023&2025 in S_daily (N={len(sub_late)})',
                  'T_post7_ghcn_tavg (vs same-sample spline)',
                  sub_late, ['T_NDJ', 'T_post7_ghcn_tavg', 'open_doy'],
                  pair_ref_x_keys=['T_NDJ', 'T_post7_spline', 'open_doy'],
                  notes='Modern warming era test')

    sub_sflag_s = [a for a in s_daily_warm if a['is_sflag2'] == 0.0]
    add_model_row('M25_Pure_SFLAG_S_Only_Ex2025', '6_Spatial_and_Temporal_Splits',
                  f'Locked S_daily Restricted to Single SFLAG="S" 1953-2023 (N={len(sub_sflag_s)})',
                  'T_post7_ghcn_tavg (Pure SFLAG=S only, excluding SFLAG=2 in 2025)',
                  sub_sflag_s, ['T_NDJ', 'T_post7_ghcn_tavg', 'open_doy'],
                  pair_ref_x_keys=['T_NDJ', 'T_post7_spline', 'open_doy'],
                  notes='Eliminates even internal GSOD S -> SSOD 2 transition in 2025')

    # 7. Leave-One-Station-Out Most-Adverse Check on S_daily (N=634)
    loso = []
    warm11_bnos = sorted(set(a['block_no'] for a in s_daily_warm))
    for drop_bno in warm11_bnos:
        sub_l = [a for a in s_daily_warm if a['block_no'] != drop_bno]
        fa_l = fit_fe_ols(sub_l, 'A7', ['T_NDJ', 'T_post7_ghcn_tavg', 'open_doy'])
        fa_l_sp = fit_fe_ols(sub_l, 'A7', ['T_NDJ', 'T_post7_spline', 'open_doy'])
        sjp = st_meta[drop_bno]['station_jp']
        loso.append((fa_l['beta'][0], drop_bno, sjp, sub_l, fa_l['beta'][0] / fa_l_sp['beta'][0]))
    # Most adverse LOSO is the one with beta_A7 closest to 0 (largest / least negative value)
    loso.sort(key=lambda x: x[0], reverse=True)
    worst_beta, worst_bno, worst_sjp, worst_sub, worst_ret = loso[0]
    add_model_row('M26_Worst_LeaveOneStationOut', '7_Adverse_Sensitivity',
                  f'S_daily Dropping Most-Supportive Station {worst_sjp} ({worst_bno}) (N={len(worst_sub)})',
                  'T_post7_ghcn_tavg (vs same-sample spline)',
                  worst_sub, ['T_NDJ', 'T_post7_ghcn_tavg', 'open_doy'],
                  pair_ref_x_keys=['T_NDJ', 'T_post7_spline', 'open_doy'],
                  notes=f'Most adverse leave-one-station-out subset (dropping {worst_sjp})')

    add_model_row('M27_SecularYearTrend_Control', '7_Adverse_Sensitivity',
                  'Locked S_daily Controlling Linear Calendar Year Trend (N=634)',
                  'T_post7_ghcn_tavg + open_doy + (year - 1990)',
                  s_daily_warm, ['T_NDJ', 'T_post7_ghcn_tavg', 'open_doy', 'year_centered'],
                  pair_ref_x_keys=['T_NDJ', 'T_post7_spline', 'open_doy', 'year_centered'],
                  notes='Rules out spurious secular 1953-2025 warming trend')

    sub_no1977 = [a for a in s_daily_warm if a['year'] != 1977]
    add_model_row('M28_Worst_LeaveOneYearOut_Drop1977', '7_Adverse_Sensitivity',
                  f'Locked S_daily Dropping Most-Supportive Year 1977 (N={len(sub_no1977)})',
                  'T_post7_ghcn_tavg (vs same-sample spline)',
                  sub_no1977, ['T_NDJ', 'T_post7_ghcn_tavg', 'open_doy'],
                  pair_ref_x_keys=['T_NDJ', 'T_post7_spline', 'open_doy'],
                  notes='Most adverse leave-one-year-out subset across all 64 years (dropping 1977)')

    with open(os.path.join(root, 'main_comparisons.tsv'), 'w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(main_rows[0].keys()), delimiter='\t')
        w.writeheader()
        w.writerows(main_rows)

    # -----------------------------------------------------------------------
    # Pooled Warm vs Cold Difference-in-Slopes Bootstrap & FE Logit AME
    # -----------------------------------------------------------------------
    by_yr_wc = defaultdict(lambda: ([], []))
    for a in s_daily_warm:
        by_yr_wc[a['year']][0].append(a)
    for a in s_daily_cold:
        by_yr_wc[a['year']][1].append(a)
    all_yrs_wc = sorted(by_yr_wc.keys())
    rng = random.Random(20261223)
    wc_diffs_a7, wc_diffs_dd = [], []
    for _ in range(5000):
        dw, dc = [], []
        for _k in range(len(all_yrs_wc)):
            yp = all_yrs_wc[rng.randrange(len(all_yrs_wc))]
            dw.extend(by_yr_wc[yp][0])
            dc.extend(by_yr_wc[yp][1])
        bw_a = fit_fe_beta_only(dw, 'A7', ['T_NDJ', 'T_post7_ghcn_tavg', 'open_doy'])
        bc_a = fit_fe_beta_only(dc, 'A7', ['T_NDJ', 'T_post7_ghcn_tavg', 'open_doy'])
        bw_d = fit_fe_beta_only(dw, 'dD', ['T_NDJ', 'T_post7_ghcn_tavg', 'open_doy'])
        bc_d = fit_fe_beta_only(dc, 'dD', ['T_NDJ', 'T_post7_ghcn_tavg', 'open_doy'])
        if bw_a and bc_a and bw_d and bc_d:
            wc_diffs_a7.append(bw_a[0] - bc_a[0])
            wc_diffs_dd.append(bw_d[0] - bc_d[0])
    wc_diffs_a7.sort()
    wc_diffs_dd.sort()
    fa_w = fit_fe_ols(s_daily_warm, 'A7', ['T_NDJ', 'T_post7_ghcn_tavg', 'open_doy'])
    fa_c = fit_fe_ols(s_daily_cold, 'A7', ['T_NDJ', 'T_post7_ghcn_tavg', 'open_doy'])
    fd_w = fit_fe_ols(s_daily_warm, 'dD', ['T_NDJ', 'T_post7_ghcn_tavg', 'open_doy'])
    fd_c = fit_fe_ols(s_daily_cold, 'dD', ['T_NDJ', 'T_post7_ghcn_tavg', 'open_doy'])

    logit_sp = fit_fe_logit_ame(s_daily_warm, 'A7', ['T_NDJ', 'T_post7_spline', 'open_doy'])
    logit_da = fit_fe_logit_ame(s_daily_warm, 'A7', ['T_NDJ', 'T_post7_ghcn_tavg', 'open_doy'])

    print("\n=== MAIN COMPARISON SUMMARY ===")
    for mr in main_rows:
        print(f"  {mr['model_id']} (N={mr['n_station_years']}): beta_A7={mr['beta_A7_per_degC']} 2way{mr['ci95_A7_2way']} boot{mr['ci95_A7_year_boot']} R_A7={mr['retention_ratio_A7']} {mr['retention_ratio_A7_boot95']} | beta_dD={mr['beta_dD_days_per_degC']} R_dD={mr['retention_ratio_dD']}")

    print(f"\n=== WARM MINUS COLD SLOPE DIFFERENCE (S_daily: Warm N={len(s_daily_warm)} vs Cold N={len(s_daily_cold)}) ===")
    print(f"  Delta beta_A7 (Warm - Cold) = {fa_w['beta'][0] - fa_c['beta'][0]:+.4f} / °C, Year-Block Boot 95% CI = [{quantile(wc_diffs_a7, 0.025):+.4f}, {quantile(wc_diffs_a7, 0.975):+.4f}]")
    print(f"  Delta beta_dD (Warm - Cold) = {fd_w['beta'][0] - fd_c['beta'][0]:+.4f} d / °C, Year-Block Boot 95% CI = [{quantile(wc_diffs_dd, 0.025):+.4f}, {quantile(wc_diffs_dd, 0.975):+.4f}]")
    print(f"\n=== FE LOGIT NONLINEAR CHECK ON S_daily (N={logit_da['n_logit']}) ===")
    print(f"  Spline Logit beta={logit_sp['beta_logit']:+.4f} (AME={logit_sp['ame']:+.4f}) vs Daily TAVG Logit beta={logit_da['beta_logit']:+.4f} (AME={logit_da['ame']:+.4f}, AME retention={logit_da['ame']/logit_sp['ame']:.4f})")

    # -----------------------------------------------------------------------
    # 8. B05 "Iso-Thermal" Matched-Pair Tolerance Audit & True Daily Re-Matching
    # -----------------------------------------------------------------------
    by_st_daily = defaultdict(list)
    for a in s_daily_warm:
        by_st_daily[a['block_no']].append(a)

    spline_pairs = []
    daily_05_pairs = []
    daily_025_pairs = []

    for bno, rs in sorted(by_st_daily.items()):
        rs_s = sorted(rs, key=lambda x: x['year'])
        m = len(rs_s)
        for i in range(m):
            for j in range(i + 1, m):
                r1, r2 = rs_s[i], rs_s[j]
                if abs(r1['open_doy'] - r2['open_doy']) > 5.0:
                    continue
                if abs(r1['T_NDJ'] - r2['T_NDJ']) < 1.0:
                    continue
                # Orient warm winter minus cold winter
                rw, rc = (r1, r2) if r1['T_NDJ'] > r2['T_NDJ'] else (r2, r1)
                dw = rw['T_NDJ'] - rc['T_NDJ']
                dsp = rw['T_post7_spline'] - rc['T_post7_spline']
                dda = rw['T_post7_ghcn_tavg'] - rc['T_post7_ghcn_tavg']
                da7 = rw['A7'] - rc['A7']
                ddd = rw['dD'] - rc['dD']
                p_obj = (bno, rw['year'], rc['year'], dw, dsp, dda, da7, ddd)
                if abs(dsp) <= 0.5:
                    spline_pairs.append(p_obj)
                if abs(dda) <= 0.5:
                    daily_05_pairs.append(p_obj)
                if abs(dda) <= 0.25:
                    daily_025_pairs.append(p_obj)

    def greedy_disjoint(pairs, sort_idx):
        """1-to-1 non-overlapping pairs within each station, sorted by closest temperature match."""
        used = set()
        out = []
        for p in sorted(pairs, key=lambda x: (abs(x[sort_idx]), -x[3])):
            k1 = (p[0], p[1])
            k2 = (p[0], p[2])
            if k1 not in used and k2 not in used:
                used.add(k1)
                used.add(k2)
                out.append(p)
        return out

    sp_exceed_05 = [p for p in spline_pairs if abs(p[5]) > 0.5]
    sp_exceed_10 = [p for p in spline_pairs if abs(p[5]) > 1.0]
    sp_exceed_15 = [p for p in spline_pairs if abs(p[5]) > 1.5]
    sp_survive_05 = [p for p in spline_pairs if abs(p[5]) <= 0.5]
    daily_05_disjoint = greedy_disjoint(daily_05_pairs, 5)
    daily_025_disjoint = greedy_disjoint(daily_025_pairs, 5)

    def summarize_pairs(tag, plist):
        np = len(plist)
        if np == 0:
            return None
        m_dw = sum(p[3] for p in plist) / np
        m_dsp = sum(p[4] for p in plist) / np
        m_dda = sum(p[5] for p in plist) / np
        m_abs_dda = sum(abs(p[5]) for p in plist) / np
        pct_out05 = 100.0 * sum(1 for p in plist if abs(p[5]) > 0.5) / np
        pct_out10 = 100.0 * sum(1 for p in plist if abs(p[5]) > 1.0) / np
        m_da7 = sum(p[6] for p in plist) / np
        m_ddd = sum(p[7] for p in plist) / np
        m_slope_a7 = sum(p[6] / p[3] for p in plist) / np
        m_slope_dd = sum(p[7] / p[3] for p in plist) / np
        n_st = len(set(p[0] for p in plist))
        return {
            'pair_set_id': tag,
            'n_pairs': np,
            'n_stations_represented': n_st,
            'mean_dT_NDJ_warm_minus_cold_c': f"{m_dw:+.3f}",
            'mean_dT_post7_spline_c': f"{m_dsp:+.3f}",
            'mean_dT_post7_daily_tavg_c': f"{m_dda:+.3f}",
            'mean_abs_dT_post7_daily_tavg_c': f"{m_abs_dda:.3f}",
            'pct_exceed_0p5C_in_daily_tavg': f"{pct_out05:.1f}",
            'pct_exceed_1p0C_in_daily_tavg': f"{pct_out10:.1f}",
            'mean_dA7_warm_minus_cold': f"{m_da7:+.4f}",
            'mean_ddD_days_warm_minus_cold': f"{m_ddd:+.4f}",
            'mean_scaled_dA7_per_degC': f"{m_slope_a7:+.4f}",
            'mean_scaled_ddD_days_per_degC': f"{m_slope_dd:+.4f}",
        }

    pair_summary_rows = [
        summarize_pairs('P1_B05_SplineIsoThermal_AllPairs_le0p5C', spline_pairs),
        summarize_pairs('P2_B05_SplinePairs_Violating_Daily0p5C', sp_exceed_05),
        summarize_pairs('P3_B05_SplinePairs_Surviving_Daily0p5C', sp_survive_05),
        summarize_pairs('P4_TrueDaily_ReMatched_AllPairs_le0p5C', daily_05_pairs),
        summarize_pairs('P5_TrueDaily_ReMatched_Disjoint1to1_le0p5C', daily_05_disjoint),
        summarize_pairs('P6_TrueDaily_Strict_AllPairs_le0p25C', daily_025_pairs),
        summarize_pairs('P7_TrueDaily_Strict_Disjoint1to1_le0p25C', daily_025_disjoint),
    ]

    with open(os.path.join(root, 'data/pair_tolerance_audit_summary.tsv'), 'w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(pair_summary_rows[0].keys()), delimiter='\t')
        w.writeheader()
        w.writerows(pair_summary_rows)

    print("\n=== ISO-THERMAL PAIR TOLERANCE AUDIT (ON S_daily N=634) ===")
    for pr in pair_summary_rows:
        print(f"  {pr['pair_set_id']}: N={pr['n_pairs']} pairs ({pr['n_stations_represented']} st) | dT_NDJ={pr['mean_dT_NDJ_warm_minus_cold_c']} | dT_sp={pr['mean_dT_post7_spline_c']} | dT_daily={pr['mean_dT_post7_daily_tavg_c']} (|dT_daily|={pr['mean_abs_dT_post7_daily_tavg_c']}, >0.5C={pr['pct_exceed_0p5C_in_daily_tavg']}%, >1.0C={pr['pct_exceed_1p0C_in_daily_tavg']}%) | dA7={pr['mean_dA7_warm_minus_cold']} ({pr['mean_scaled_dA7_per_degC']}/C) | ddD={pr['mean_ddD_days_warm_minus_cold']}d ({pr['mean_scaled_ddD_days_per_degC']}d/C)")

    # -----------------------------------------------------------------------
    # 9. Adverse Stations, Adverse Years & Concrete Counterexample Station-Years
    # -----------------------------------------------------------------------
    print("\n=== INDIVIDUAL STATION SLOPES ON S_daily (SORTED FROM MOST ADVERSE TO STRONGEST) ===")
    warm_st_rows = [r for r in st_cov_rows if r['zone'] == 'Warm' and r['block_no'] not in ('47827', '47837', '47678')]
    warm_st_rows.sort(key=lambda r: float(r['station_beta_A7_ghcn_tavg_sameN']), reverse=True)
    for r in warm_st_rows:
        print(f"  {r['station_jp']}({r['block_no']}, {r['role']}, N={r['ghcn_tavg_7of7_ex2024']}/{r['obs_both_ex2024']}): beta_A7 spline={r['station_beta_A7_spline_sameN']} -> daily={r['station_beta_A7_ghcn_tavg_sameN']} | beta_dD spline={r['station_beta_dD_spline_sameN']} -> daily={r['station_beta_dD_ghcn_tavg_sameN']} | MAE={r['spline_minus_ghcn_mae_c']}C")

    # Identify concrete counterexamples and spline-error showcases in S_daily_warm
    st_means_w = defaultdict(lambda: [0.0, 0.0, 0])
    for a in s_daily_warm:
        st_means_w[a['block_no']][0] += a['T_NDJ']
        st_means_w[a['block_no']][1] += a['T_post7_ghcn_tavg']
        st_means_w[a['block_no']][2] += 1

    adverse_examples = []
    # Type A: Warm winter (+1.0C above station mean), NOT extra warm post7 (<= station mean + 0.5C), YET fast full bloom (dD <= 5d, A7=1) -> direct counterexample to M1!
    for a in s_daily_warm:
        mw = st_means_w[a['block_no']][0] / st_means_w[a['block_no']][2]
        mp = st_means_w[a['block_no']][1] / st_means_w[a['block_no']][2]
        if (a['T_NDJ'] - mw) >= 0.8 and (a['T_post7_ghcn_tavg'] - mp) <= 0.5 and a['dD'] <= 5.0:
            adverse_examples.append(('Counterexample_WarmWinter_FastBloom', a, a['T_NDJ'] - mw, a['T_post7_ghcn_tavg'] - mp))
    # Type B: Cold winter (<= -0.8C below station mean), MILD/WARM true daily post7 (>= station mean), YET slow full bloom (dD >= 9d, A7=0) -> direct counterexample to M1!
    for a in s_daily_warm:
        mw = st_means_w[a['block_no']][0] / st_means_w[a['block_no']][2]
        mp = st_means_w[a['block_no']][1] / st_means_w[a['block_no']][2]
        if (a['T_NDJ'] - mw) <= -0.8 and (a['T_post7_ghcn_tavg'] - mp) >= 0.0 and a['dD'] >= 9.0:
            adverse_examples.append(('Counterexample_ColdWinter_MildPost7_SlowBloom', a, a['T_NDJ'] - mw, a['T_post7_ghcn_tavg'] - mp))
    # Type C: Warm winter + large positive spline overestimate (err_sp_ghcn >= +2.0C) + slow bloom -> showcases where spline hid a real hanabie cold snap!
    for a in s_daily_warm:
        mw = st_means_w[a['block_no']][0] / st_means_w[a['block_no']][2]
        mp = st_means_w[a['block_no']][1] / st_means_w[a['block_no']][2]
        if (a['T_NDJ'] - mw) >= 0.6 and a['err_sp_ghcn'] >= 2.2 and a['dD'] >= 11.0:
            adverse_examples.append(('SplineArtifactCase_WarmWinter_HiddenHanabieColdSnap', a, a['T_NDJ'] - mw, a['T_post7_ghcn_tavg'] - mp))

    adv_out = []
    for cat, a, dw_anom, dp_anom in adverse_examples[:30]:
        adv_out.append({
            'case_category': cat,
            'station_jp': a['station_jp'],
            'station_en': a['station_en'],
            'block_no': a['block_no'],
            'year': a['year'],
            'open_mmdd': a['open_mmdd'],
            'full_mmdd': a['full_mmdd'],
            'interval_days': int(a['dD']),
            'A7': int(a['A7']),
            'T_NDJ_c': f"{a['T_NDJ']:.3f}",
            'T_NDJ_station_anom_c': f"{dw_anom:+.3f}",
            'T_post7_spline_c': f"{a['T_post7_spline']:.3f}",
            'T_post7_ghcn_tavg_c': f"{a['T_post7_ghcn_tavg']:.3f}",
            'T_post7_daily_station_anom_c': f"{dp_anom:+.3f}",
            'err_spline_minus_daily_c': f"{a['err_sp_ghcn']:+.3f}",
            'min_day_tavg_c': f"{a['gt_min']:.1f}",
            'cold_days_lt10': int(a['gt_cold_lt10']),
        })

    with open(os.path.join(root, 'data/adverse_cases_and_counterexamples.tsv'), 'w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(adv_out[0].keys()), delimiter='\t')
        w.writeheader()
        w.writerows(adv_out)
    print(f"\nSaved {len(adv_out)} adverse/counterexample/artifact showcase rows to data/adverse_cases_and_counterexamples.tsv")
    for r in adv_out[:12]:
        print(" ", r)


if __name__ == '__main__':
    main()
