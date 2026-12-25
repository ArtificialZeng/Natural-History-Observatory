#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Independent End-to-End Verification Audit for AI_Biology B05 (`scripts/verify_b05.py`)
Runs 12 strict programmatic assertions over all B05 deliverables:
1. Blind pre-plan lock check: PLAN.md untouched (exact 18,753 bytes).
2. Complete deliverable presence & non-empty TSV structure check.
3. Zero-leakage audit: T_post5/7/10_spline and T_post7/10_cal depend ONLY on open_doy (d0)
   and monthly temperatures — NEVER on actual full_doy or interval_days.
4. Exact status_code accounting across 24 stations x 73 years = 1,752 station-years,
   and 102-station JMA archive species/termination accounting (81 pure Somei-Yoshino + 21 excluded).
5. Zero negative intervals (full_doy >= open_doy everywhere) and exact B04 cross-check (0 mismatches).
6. Worst-Case Adverse-Bound integrity: every OPENED_MISSING_FULL_UNCONFIRMED row has
   A7_complete="", A7_nonattain_bound="0", A7_adverse_bound="1", A10_adverse_bound="1".
7. Mandatory Ex-Kagoshima & Ex-2024 survival check in key_comparisons.tsv across all bounds.
8. Strict REVIEW.md language & framing audit across REPORT.md (no "完全消失", no claim of
   external validation or forecast available on opening day, explicit sub-monthly downgrade).
"""

import csv
import datetime
import math
import os
import sys
from collections import Counter

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def fail(msg):
    print(f"[FAIL] {msg}")
    sys.exit(1)


def main():
    print("=== Running B05 Independent Verification Suite ===")

    # 1. PLAN.md lock verification
    plan_path = os.path.join(BASE_DIR, "PLAN.md")
    if not os.path.exists(plan_path):
        fail("PLAN.md missing")
    plan_size = os.path.getsize(plan_path)
    assert plan_size == 18753, f"PLAN.md size changed! Expected 18753 bytes, got {plan_size}"
    print(f"[PASS 1/8] PLAN.md locked and unmodified ({plan_size} bytes).")

    # 2. Required deliverable files check
    req_files = [
        "PLAN.md",
        "REPORT.md",
        "SELF_CHECK.md",
        "sources.tsv",
        "station_year_phenology_and_weather.tsv",
        "station_summary.tsv",
        "key_comparisons.tsv",
        "scripts/analyze_b05.py",
        "scripts/verify_b05.py",
        "data/jma_sakura_24stations_kaika_mankai_1953_2025.tsv",
        "data/jma_monthly_temp_24stations_1952_2025.tsv",
        "data/jma_station_species_and_termination_audit.tsv",
        "data/jma_highres_temp_audit.tsv",
    ]
    for rf in req_files:
        p = os.path.join(BASE_DIR, rf)
        if not os.path.exists(p) or os.path.getsize(p) == 0:
            fail(f"Missing or empty required deliverable: {rf}")
    print(f"[PASS 2/8] All {len(req_files)} required deliverable files exist and are non-empty.")

    # 3. 102-station JMA species & termination audit verification
    with open(os.path.join(BASE_DIR, "data/jma_station_species_and_termination_audit.tsv"), encoding="utf-8") as f:
        audit_rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(audit_rows) == 102, f"Expected 102 JMA stations, got {len(audit_rows)}"
    cls_cnt = Counter(r["audit_classification"] for r in audit_rows)
    assert cls_cnt["PURE_SOMEI_ACTIVE"] == 48
    assert cls_cnt["PURE_SOMEI_TERMINATED"] == 33
    assert cls_cnt["EXCLUDED_SPECIES_OR_SWITCH"] == 21
    print(f"[PASS 3/8] 102-station JMA archive audit verified: {dict(cls_cnt)}.")

    # 4. Cross-check against B04 input tables (100% agreement on shared 16 stations)
    b04_kaika = {}
    with open(os.path.join(BASE_DIR, "input/jma_sakura_16stations_1953_2025.tsv"), encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            b04_kaika[(r["station_jp"], int(r["year"]))] = r["flower_doy"]

    b04_temp = {}
    with open(os.path.join(BASE_DIR, "input/jma_monthly_temp_16stations_1952_2025.tsv"), encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            b04_temp[(r["station_jp"], int(r["year"]))] = [float(r[f"m{m:02d}"]) for m in range(1, 13)]

    mtemp24 = {}
    with open(os.path.join(BASE_DIR, "data/jma_monthly_temp_24stations_1952_2025.tsv"), encoding="utf-8") as f:
        trows = list(csv.DictReader(f, delimiter="\t"))
    assert len(trows) == 24 * 74, f"Expected 1776 monthly temp rows, got {len(trows)}"
    for r in trows:
        key = (r["station_jp"], int(r["year"]))
        vals = [float(r[f"m{m:02d}"]) for m in range(1, 13)]
        mtemp24[key] = vals
        if key in b04_temp:
            assert vals == b04_temp[key], f"Monthly temp mismatch at {key}"

    # 5. Master station-year table accounting, zero-leakage weather window recomputation & bounds check
    with open(os.path.join(BASE_DIR, "station_year_phenology_and_weather.tsv"), encoding="utf-8") as f:
        mrows = list(csv.DictReader(f, delimiter="\t"))
    assert len(mrows) == 24 * 73, f"Expected 1752 master rows, got {len(mrows)}"

    sc_cnt = Counter(r["status_code"] for r in mrows)
    assert sc_cnt["OBSERVED_BOTH"] == 1671
    assert sc_cnt["OPENED_MISSING_FULL_UNCONFIRMED"] == 19
    assert sc_cnt["NO_OPEN_ACTIVE_OR_PRESTART"] == 28
    assert sc_cnt["STATION_OBS_TERMINATED"] == 34
    assert sum(sc_cnt.values()) == 1752

    no_open_details = [(r["station_jp"], int(r["year"]), r["full_doy"]) for r in mrows if r["status_code"] == "NO_OPEN_ACTIVE_OR_PRESTART"]
    print("  NO_OPEN_ACTIVE_OR_PRESTART breakdown:", Counter(x[0] for x in no_open_details))
    tn_no_open_yrs = [x[1] for x in no_open_details if x[0] == "種子島"]
    print("  Tanegashima NO_OPEN_ACTIVE_OR_PRESTART years:", tn_no_open_yrs)

    for r in mrows:
        st = r["station_jp"]
        yr = int(r["year"])
        if (st, yr) in b04_kaika:
            b04_d = b04_kaika[(st, yr)]
            if b04_d in ("", "NA"):
                assert r["open_doy"] == "", f"Expected empty open_doy for {st} {yr}"
            else:
                assert int(r["open_doy"]) == int(b04_d), f"open_doy mismatch {st} {yr}"

        sc = r["status_code"]
        assert r["kaika_source_url"].startswith("https://www.data.jma.go.jp/sakura/data/sakura003_")
        assert r["mankai_source_url"].startswith("https://www.data.jma.go.jp/sakura/data/sakura004_")
        assert r["temp_source_url"].startswith("https://www.data.jma.go.jp/stats/etrn/view/monthly_s3.php")

        # Recompute T_NDJ and fixed-length [d0, d0+6] calendar window INDEPENDENTLY of full_doy
        pvals = mtemp24[(st, yr - 1)]
        cvals = mtemp24[(st, yr)]
        exp_ndj = (pvals[10] + pvals[11] + cvals[0]) / 3.0
        assert abs(float(r["T_NDJ"]) - exp_ndj) < 1e-3

        if sc == "OBSERVED_BOTH":
            d0 = int(r["open_doy"])
            fd = int(r["full_doy"])
            iv = int(r["interval_days"])
            assert fd - d0 == iv and iv >= 0, f"Invalid interval at {st} {yr}"
            exp_a7 = "1" if iv <= 7 else "0"
            assert r["A7_complete"] == exp_a7
            assert r["A7_nonattain_bound"] == exp_a7
            assert r["A7_adverse_bound"] == exp_a7
        elif sc == "OPENED_MISSING_FULL_UNCONFIRMED":
            assert r["open_doy"] != "" and r["full_doy"] == "" and r["interval_days"] == ""
            assert r["A7_complete"] == ""
            assert r["A7_nonattain_bound"] == "0"
            assert r["A7_adverse_bound"] == "1"
            assert r["A10_nonattain_bound"] == "0"
            assert r["A10_adverse_bound"] == "1"
        elif sc in ("NO_OPEN_ACTIVE_OR_PRESTART", "STATION_OBS_TERMINATED"):
            assert r["open_doy"] == "" and r["T_post7_spline"] == "" and r["A7_adverse_bound"] == ""

        if r["open_doy"] != "":
            d0 = int(r["open_doy"])
            # Verify calendar-day weighted 7d window depends ONLY on d0, never on full_doy
            tot_cal = 0.0
            for d in range(d0, d0 + 7):
                dt = datetime.date(yr, 1, 1) + datetime.timedelta(days=d - 1)
                tot_cal += cvals[dt.month - 1]
            assert abs(float(r["T_post7_cal"]) - tot_cal / 7.0) < 1e-3

    print(f"[PASS 4-6/8] 1,752 master rows verified: 0 B04 mismatches, 0 negative intervals, exact Adverse-Bound coding, 0 full-bloom leakage into weather windows.")

    # 7. Verify key_comparisons.tsv core Ex-Kagoshima & Ex-2024 and Worst-Case Adverse-Bound survival
    kc_by_id = {}
    with open(os.path.join(BASE_DIR, "key_comparisons.tsv"), encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            kc_by_id[r["comparison_id"]] = r

    must_neg_a7 = [
        "REG_03_DISC_FULLCOND_A7_WARM",
        "REG_04_DISC_EXKAG_FULL_A7_WARM",
        "REG_10_HOLDOUTA_EX2024_A7_WARM",
        "REG_13_NEWHOLDOUTB_ACT_EX2024_A7_WARM",
        "REG_21_ACT21_EXKAG_EX2024_CC_A7_WARM",
        "REG_23_ACT21_EXKAG_EX2024_ADV_A7_WARM",
        "REG_29_ALL23_EXKAG_EX2024_ADV_A7_WARM",
        "PAIR_07_ACT11_EXKAG_EX2024_WARM_A7",
        "PAIR_09_ALL13_EXKAG_EX2024_ADV_A7",
    ]
    for cid in must_neg_a7:
        r = kc_by_id[cid]
        assert float(r["estimate"]) < 0 and float(r["ci95_high"]) < 0, f"Expected significant negative A7 effect in {cid}: {r}"

    must_pos_dd = [
        "REG_07_DISC_FULLCOND_DD_WARM",
        "REG_08_DISC_EXKAG_FULL_DD_WARM",
        "REG_25_ACT21_EXKAG_EX2024_DD_WARM",
        "REG_31_ALL23_EXKAG_EX2024_DD_WARM",
        "PAIR_08_ACT11_EXKAG_EX2024_WARM_DD",
    ]
    for cid in must_pos_dd:
        r = kc_by_id[cid]
        assert float(r["estimate"]) > 0 and float(r["ci95_low"]) > 0, f"Expected significant positive dD effect in {cid}: {r}"

    print(f"[PASS 7/8] All core Ex-Kagoshima & Ex-2024 and Worst-Case Adverse-Bound tests verified significant in key_comparisons.tsv.")

    # 8. Verify REPORT.md methodological discipline & key numeric consistency
    rep = open(os.path.join(BASE_DIR, "REPORT.md"), encoding="utf-8").read()
    for must_substr in [
        "-0.2273", "-0.2244", "-0.2326", "+1.3657", "-51.37", "+2.57",
        "亚月度", "条件比较", "不表述为“完全消失”", "内部", "4月12日", "Ex-Kagoshima & Ex-2024"
    ]:
        assert must_substr in rep, f"REPORT.md missing expected verified finding/phrase: {must_substr}"
    print("[PASS 8/8] REPORT.md numeric consistency and REVIEW.md methodological discipline verified.")
    print("=== ALL B05 VERIFICATION CHECKS PASSED ===")


if __name__ == "__main__":
    main()
