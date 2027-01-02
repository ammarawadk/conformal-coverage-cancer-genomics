# Prevalence-audit scoping: what the pool looks like

> **Superseded in part.** This note concluded that the narrow pool was too small to
> support a prevalence statistic. The corrected query in `PREVALENCE_SCREEN.md` returns
> 28 records and does support one. The pool sizes, the access constraint and the
> competing paper recorded below still stand.

Searches run 2026-12-30. Recorded for reproducibility.

## Pool sizes

| Frame | Source | Query | Hits |
|---|---|---|---|
| conformal + SMOTE/oversampling/imbalance, biomedical | PubMed | "conformal prediction"[TIAB] AND (SMOTE OR oversampling OR imbalanced)[TIAB] | **14** |
| same, all fields | Consensus | conformal prediction SMOTE oversampling imbalanced biomedical clinical | 200 returned, **28** with "conformal" in the title |
| any applied conformal, biomedical, 2023- | PubMed | "conformal prediction"[TIAB], 2023- | **320** |
| of those, coverage / prediction sets | PubMed | + (coverage OR "prediction sets")[TIAB], 2023- | **170** |

Of the 14 PubMed hits on the narrow frame, exactly **one** (Front Med 2026,
doi 10.3389/fmed.2026.1986834) visibly combines SMOTE with conformal prediction. The rest are
cheminformatics papers that use Mondrian conformal prediction as the imbalance remedy, which is the
correct construction, not the defective one. **The narrow "conformal + SMOTE" pool is too small to
support a prevalence statistic.**

## Access constraint on the wide frame

Pilot on the 20 most recent of the 170: only **3 have PubMed Central full text**. Abstracts report a
coverage figure in 12 of 20 but a calibration-set size in 1 of 20. So an n_cal feasibility audit
across the literature cannot be automated from PMC; it needs per-paper fetching, which caps a
realistic sample at roughly 40-60 papers rather than all 170.

## Competing paper found during scoping

Opoku and Banahene, *Feature leakage and marginal conformal coverage overstate ICU acute kidney
injury prediction*, Int J Med Inform 225:106857 (online 2026-12-08),
doi 10.1016/j.ijmedinf.2026.106857 (read at abstract level only). Retrospective cohort of 20,401 ICU
patients across two hospitals, developed at one and validated at the other, repeated in MIMIC-IV and
eICU. Whole-stay feature aggregation inflated discrimination by +0.151 AUC. A marginal conformal rule
met its 90% target overall while covering 14.3% of patients who developed AKI; class-conditional
calibration restored 88.4%. The authors prove class coverage can fall to zero once the class is rarer
than the miscoverage level.

This is the same genre as our planned audit, at Q1 scale, published five weeks ago. Its leakage is
*feature* leakage, not calibration-set contamination, so our mechanism is still unclaimed. But it
shows the genre is being filled quickly, and it sets the bar for what a Q1 version looks like: a
large real cohort, external validation at a second site, replication in two further independent
datasets, a proof, and an explicit reporting recommendation to the field.
