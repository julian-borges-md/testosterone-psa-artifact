"""Calibrate the genetic PSA slope against randomized trial evidence.

Peer review asked for the trial evidence on expected PSA change under
testosterone treatment. That evidence does more than sit in the Discussion:
converted onto the exposure scale this study uses, it is an external check
on the primary estimate.

The chain is: a trial raises serum total testosterone by a stated amount and
reports the PSA change; the Vermeulen equation converts that shift onto the
bioavailable scale; the fitted UK Biobank male distribution converts it into
standard deviations; the reported PSA change becomes a slope in natural log
units per SD, directly comparable with the inverse variance weighted estimate.

Nothing here is an input to the Mendelian randomization. It is a comparison,
and the achieved on treatment concentration is swept rather than assumed,
because the source reports it as "midnormal" rather than as a number.

Constants duplicate Supplementary Methods section 4 and src/stage7_matrix/
assemble_v3.py; check_manuscript.py asserts the two agree.
"""
import os
import numpy as np

# -- Vermeulen 1999 constants, as in Supplementary Methods section 4 ---------
Kt, Ka, MWalb = 1.0e9, 3.6e4, 66500.0
SHBG_MED, ALB = 38.9, 43.0
TT_MEAN, TT_SD = 12.2, 3.5           # Hynes 2024, UK Biobank men, n = 16,237
NG_DL_TO_NMOL_L = 0.03467            # testosterone, MW 288.42 g/mol


def vermeulen(T_nM, S_nM, alb_gL):
    T, S = np.asarray(T_nM) * 1e-9, S_nM * 1e-9
    A = alb_gL / MWalb
    N = 1 + Ka * A
    aa = N * Kt
    bb = N + Kt * (S - T)
    FT = (-bb + np.sqrt(bb ** 2 + 4 * aa * T)) / (2 * aa)
    return FT * 1e12, N * FT * 1e9   # free pmol/L, bioavailable nmol/L


# -- the trial: Cunningham 2019, J Clin Endocrinol Metab 104:6238-6246 -------
# Testosterone Trials, 790 hypogonadal men aged 65 or over, 12 months.
TRIAL = dict(
    baseline_total_T_ng_dL=232.0,
    psa_t_base=1.14, psa_t_change=0.47,      # testosterone arm, ng/mL
    psa_p_base=1.25, psa_p_change=0.06,      # placebo arm, ng/mL
)

# -- PSA response on the natural log scale ----------------------------------
d_ln_psa_t = np.log((TRIAL["psa_t_base"] + TRIAL["psa_t_change"]) / TRIAL["psa_t_base"])
d_ln_psa_p = np.log((TRIAL["psa_p_base"] + TRIAL["psa_p_change"]) / TRIAL["psa_p_base"])
d_ln_psa = d_ln_psa_t - d_ln_psa_p

# -- SD of bioavailable testosterone, from the fitted total T lognormal -----
sig = np.sqrt(np.log(1 + (TT_SD / TT_MEAN) ** 2))
mu = np.log(TT_MEAN) - 0.5 * sig ** 2
rng = np.random.default_rng(20261207)
tt_draws = rng.lognormal(mean=mu, sigma=sig, size=4_000_000)
_, bt_draws = vermeulen(tt_draws, SHBG_MED, ALB)
BT_MEAN, BT_SD = float(bt_draws.mean()), float(bt_draws.std(ddof=1))

# -- the exposure contrast the trial delivered ------------------------------
base_nM = TRIAL["baseline_total_T_ng_dL"] * NG_DL_TO_NMOL_L
_, bt_base = vermeulen(base_nM, SHBG_MED, ALB)

ACHIEVED_NG_DL = [400.0, 450.0, 500.0, 550.0, 600.0]   # swept, not assumed
rows = []
for ach in ACHIEVED_NG_DL:
    _, bt_ach = vermeulen(ach * NG_DL_TO_NMOL_L, SHBG_MED, ALB)
    shift_sd = (float(bt_ach) - float(bt_base)) / BT_SD
    rows.append((ach, float(bt_ach), shift_sd, d_ln_psa / shift_sd))


# -- where the trial baseline sits relative to the saturation threshold ------
# The saturation model is stated on the serum TOTAL testosterone scale, 4 to
# 8 nmol/L. The trial baseline is converted onto the same bioavailable scale
# as the thresholds so the two can be compared without leaving the scale the
# analysis uses.
THRESHOLDS_TOTAL_NMOL = [4.0, 6.0, 8.0]
thr_rows = []
for thr in THRESHOLDS_TOTAL_NMOL:
    _, bthr = vermeulen(thr, SHBG_MED, ALB)
    thr_rows.append((thr, float(bthr)))
base_total_nM = base_nM
above_all = all(base_total_nM >= t for t, _ in thr_rows)

# -- the estimate it is compared with ---------------------------------------
IVW, IVW_LO, IVW_HI = 0.085, 0.042, 0.127

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   "results", "trial_calibration", "calibration.tsv")
with open(OUT, "w", encoding="utf-8") as fh:
    fh.write("quantity\tvalue\n")
    fh.write("d_ln_psa_treatment\t%.6f\n" % d_ln_psa_t)
    fh.write("d_ln_psa_placebo\t%.6f\n" % d_ln_psa_p)
    fh.write("d_ln_psa_net\t%.6f\n" % d_ln_psa)
    fh.write("bioavailable_T_mean_nmol_L\t%.4f\n" % BT_MEAN)
    fh.write("bioavailable_T_sd_nmol_L\t%.4f\n" % BT_SD)
    fh.write("bioavailable_T_baseline_nmol_L\t%.4f\n" % float(bt_base))
    for ach, bt_ach, shift_sd, slope in rows:
        fh.write("achieved_%d_bioavail_nmol_L\t%.4f\n" % (int(ach), bt_ach))
        fh.write("achieved_%d_shift_sd\t%.4f\n" % (int(ach), shift_sd))
        fh.write("achieved_%d_implied_slope\t%.4f\n" % (int(ach), slope))
    slopes = [r[3] for r in rows]
    fh.write("implied_slope_min\t%.4f\n" % min(slopes))
    fh.write("implied_slope_max\t%.4f\n" % max(slopes))
    fh.write("ivw_estimate\t%.4f\n" % IVW)
    fh.write("ivw_ci_low\t%.4f\n" % IVW_LO)
    fh.write("ivw_ci_high\t%.4f\n" % IVW_HI)
    inside = all(IVW_LO <= s <= IVW_HI for s in slopes)
    fh.write("all_implied_slopes_within_ivw_ci\t%s\n" % ("yes" if inside else "no"))
    fh.write("trial_baseline_total_T_nmol_L\t%.4f\n" % base_total_nM)
    for thr, bthr in thr_rows:
        fh.write("saturation_threshold_%d_bioavail_nmol_L\t%.4f\n" % (int(thr), bthr))
    fh.write("trial_baseline_at_or_above_all_thresholds\t%s\n" % ("yes" if above_all else "no"))

print("Trial calibration, Cunningham 2019 against the primary IVW estimate")
print("  net PSA response          %.4f natural log units (treatment %.4f, placebo %.4f)"
      % (d_ln_psa, d_ln_psa_t, d_ln_psa_p))
print("  bioavailable T            mean %.3f, SD %.3f nmol/L" % (BT_MEAN, BT_SD))
print("  baseline 232 ng/dL        %.3f nmol/L bioavailable" % float(bt_base))
print("  achieved  bioavail  shift(SD)  implied slope (ln units per SD)")
for ach, bt_ach, shift_sd, slope in rows:
    print("  %4d ng/dL   %5.3f     %5.3f      %.4f%s"
          % (ach, bt_ach, shift_sd, slope,
             "  (inside IVW CI)" if IVW_LO <= slope <= IVW_HI else "  (OUTSIDE IVW CI)"))
print("  IVW estimate              %.3f (%.3f to %.3f)" % (IVW, IVW_LO, IVW_HI))
print("  trial baseline            %.3f nmol/L total, %.3f nmol/L bioavailable"
      % (base_total_nM, float(bt_base)))
for thr, bthr in thr_rows:
    print("  saturation %d nmol/L total  =  %.3f nmol/L bioavailable  -> baseline is %s it"
          % (int(thr), bthr, "at or above" if base_total_nM >= thr else "below"))
print("  wrote %s" % OUT)
