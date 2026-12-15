"""Diagnostic performance of the single ELISA markers and the three-protein ELISA panel (Supplemental Table S20).

All models use log2(ng/mL + 1) inputs standardised within each training fold or bootstrap sample (tae_common.py),
as for the panel and the combined models, so the SNCA row equals 'ELISA SNCA alone' in panel_cv.py
(Supplemental Table S27).
Columns: in-sample (apparent) AUC; .632+ bootstrap AUC (1000 resamples, 2.5th-97.5th percentiles of the
out-of-bag AUCs); cross-validated AUC, mean (SD) over 20 repetitions of pair-grouped 5-fold CV; P from the
matched-pair bootstrap (4000 resamples) of the AUC difference from the panel on the out-of-fold probabilities
averaged across repetitions. Youden cutoffs, sensitivity and specificity (raw ng/mL) are in notebook §6.
Reported (2026-12-15): FAP 0.809 (0.694-0.914), 0.800 (0.005), P < .001; SNCA 0.858 (0.741-0.961), 0.851 (0.004),
P = .14; S100A12 0.777 (0.642-0.899), 0.769 (0.004), P < .001; panel 0.914 (0.821-0.981), 0.903 (0.006).
Usage:  python elisa_single_markers_s20.py [DATA_DIR] [OUT_DIR]
Output: OUT_DIR/elisa_single_markers_s20.xlsx
"""
import pandas as pd
from tae_common import (data_dir, out_dir, load_core, ELISA3, COVARIATES, pair_grouped_cv,
                        apparent_and_632plus, pair_bootstrap)

DATA, OUT = data_dir(), out_dir()
D = load_core(DATA)
covs = COVARIATES['agesexcentre']          # not used by protein-only models; kept for the shared interface
MODELS = {'3-protein panel': ELISA3, 'FAP': ['E_FAP'], 'SNCA': ['E_SNCA'], 'S100A12': ['E_S100A12']}
rows, oof = [], {}
for name, cols in MODELS.items():
    m, s, P = pair_grouped_cv(D, cols, [], covs, 'infold')
    app, b632, lo, hi = apparent_and_632plus(D, cols, [], covs, 'infold')
    oof[name] = P
    rows.append(dict(marker=name, n=len(D), apparent_AUC=app, boot632_AUC=b632, boot632_lo=lo, boot632_hi=hi,
                     CV_AUC=m, CV_SD=s))
for r in rows:
    if r['marker'] != '3-protein panel':
        d, clo, chi, p = pair_bootstrap(D, oof[r['marker']], oof['3-protein panel'])
        r.update(diff_vs_panel=d, diff_lo=clo, diff_hi=chi, P_vs_panel=p)
    print(f"{r['marker']:16s} apparent {r['apparent_AUC']:.3f} | .632+ {r['boot632_AUC']:.3f} "
          f"({r['boot632_lo']:.3f}-{r['boot632_hi']:.3f}) | CV {r['CV_AUC']:.3f} ({r['CV_SD']:.3f})"
          + (f" | P vs panel {r['P_vs_panel']:.3f}" if 'P_vs_panel' in r else ''))
pd.DataFrame(rows).to_excel(OUT / 'elisa_single_markers_s20.xlsx', index=False)
print(f"saved {OUT / 'elisa_single_markers_s20.xlsx'}")
