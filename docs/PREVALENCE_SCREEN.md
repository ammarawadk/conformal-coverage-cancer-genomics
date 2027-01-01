# How often is the calibration split taken after resampling? A census of the indexed literature

Run 2026-12-31. The scoping note in `PREVALENCE_SCOPING.md` established that the pool is small.
This file records the screen itself. Because the pool is small the screen is a census of the
frame, not a sample from it, and the counts below are complete within that frame.

## Frame

PubMed, title/abstract:

    "conformal prediction"[TIAB] AND (SMOTE[TIAB] OR oversampling[TIAB] OR "over-sampling"[TIAB]
                                      OR imbalanced[TIAB] OR resampling[TIAB])

22 records, of which two pairs are the same work in preprint and journal form
(PMID 41445631 / 42333248, and 41394588 / 42444711), so **20 distinct works**.

## Classification rule

Applied to title and abstract, then checked by reading each abstract:

- **resampling + order stated** — combines class-imbalance resampling with conformal prediction
  and says where the calibration set is taken.
- **resampling, order unstated** — combines the two without saying.
- **conformal as the remedy** — uses Mondrian, class-conditional, aggregated or cross-conformal
  prediction *instead of* resampling.
- **no resampling** — no class-imbalance resampling in the pipeline.

## Result

| Class | Records |
|---|---|
| conformal as the remedy | 10 |
| no resampling | 8 |
| resampling + order stated | 2 |
| resampling, order unstated | 2 |

**Calibration set taken after synthetic oversampling: 0 of 22.**

The two records that combine resampling with conformal prediction and state the order both
take it in the safe order:

- **PMID 42107321**, Comput Methods Programs Biomed 2026, doi 10.1016/j.cmpb.2026.109429.
  "The Norwegian cohort was split into proper-training, calibration, and internal test sets.
  Class imbalance in the proper-training split was handled using Random Over-Sampling Examples."
  Empirical coverage 0.901 against a 0.90 target.
- **PMID 43121394**, Front Med 2026, doi 10.3389/fmed.2026.1986834. Three-way split into
  training, calibration and held-out test; oversampler comparison run entirely within
  cross-validation folds; Mondrian class-conditional split conformal. The paper names
  resampling leakage as a defect it is guarding against.

The two flagged "order unstated" resolve on reading:

- **PMID 34100609** (GHOST) states that its procedures do not require resampling of the
  training data; resampling appears only as a comparator.
- **PMID 33347274** uses stratified **under**-sampling inside bagging with Mondrian conformal
  prediction. That is real-point resampling, and it is taken from the
  training data rather than from the calibration set. Regime D of this study shows that
  real-point resampling before the split costs as much coverage as SMOTE does, so an order
  error here would matter; what puts this record outside the audit is that the resampling is
  confined to the training fold.

## What the census does and does not show

The ten "conformal as the remedy" records are the reason the count is zero. The convention in
this literature is Mondrian or aggregated conformal prediction, which is the correct remedy for
imbalance and leaves no resampled points anywhere near the calibration set. Two of them say so
outright: Norinder and Boyer (doi 10.1016/j.jmgm.2017.01.008) report that explicit balancing
measures "are shown not to be required", and Esposito et al. (doi 10.1021/acs.jcim.1c00160)
present threshold adjustment as an alternative that avoids resampling entirely.

**Blind spot.** The pipeline audited in this paper is published in PeerJ Computer Science, which
is not indexed in MEDLINE: a PubMed search returns nothing for it. A frame built on PubMed
therefore cannot see the one case we know of. The census bounds how often the defect appears in
the *indexed biomedical* literature; it does not bound how often it appears in the computer
science venues where applied genomics pipelines are also published, nor in unpublished code.

## Reading

The defect is not a widespread practice that has gone unnoticed. It is a failure mode that the
field's own convention happens to sidestep, which is why nobody has had cause to measure it.
That makes the protection incidental rather than understood: a pipeline that adopts marginal
split conformal prediction and SMOTE, each standard on its own, walks into it with nothing in
the literature to warn it. The feasibility arithmetic of Section 3.1 then hides the result.

Source: PubMed. All DOIs above resolve.

## Correction, 2 January 2027: the query missed a word form

The first screen's query matched `imbalanced` in title or abstract but not `imbalance`,
and returned 22 records. The documented query is

    "conformal prediction"[tiab] AND (SMOTE[tiab] OR oversampling[tiab] OR imbalance[tiab]
                                      OR imbalanced[tiab] OR resampling[tiab])

which returns **28 records**, 26 distinct works once the two preprint and journal pairs are
merged. PubMed does index PeerJ Computer Science, so that venue is not a gap in coverage.

The six records the first query missed, screened here (source: PubMed):

| PMID | Work | What it does | Category |
|---|---|---|---|
| 36615411 | Norinder 2022, *Molecules*, doi 10.3390/molecules28010217 | Mondrian aggregated conformal prediction; states the imbalance problem is handled "without the use of over- and/or under-sampling" | Mondrian, no resampling |
| 36534483 | Sapounidou et al. 2023, *Chem Res Toxicol*, doi 10.1021/acs.chemrestox.2c00267 | Compared five protocols for imbalance; conformal prediction gave the most balanced class definition | CP as the remedy |
| 41458068 | Bhattacharyya et al. 2026, *Health Inf Sci Syst*, doi 10.1007/s13755-025-00412-z | F1-score-based sampling during training, with conformal analysis for fairness across demographics | Resampling with CP; order not stated in the abstract |
| 42656157 | Papadopoulos 2026, *Philos Trans A*, doi 10.1098/rsta.2025.0071 | Review of conformal prediction for multi-label learning; label imbalance discussed, no resampling | Review |
| 42180360 | Millar et al. 2026, *medRxiv*, doi 10.64898/2026.05.12.26353057 | Marginal CP covers the minority class at 16.9%; class-conditional CP raises it to 77.5% | Class-conditional |
| 43166011 | Opoku and Banahene 2027, *Int J Med Inform*, doi 10.1016/j.ijmedinf.2026.106857 | Already cited in the manuscript: a marginal rule meeting 90% overall while covering 14.3% of AKI patients | Class-conditional |

Three further records that the corrected query adds and the first screen did not hold:

| PMID | Work | What it does | Category |
|---|---|---|---|
| 28135672 | Norinder and Boyer 2017, *J Mol Graph Model*, doi 10.1016/j.jmgm.2017.01.008 | Aggregated conformal prediction as an alternative to balancing; states explicit balancing measures are not required | Aggregated, no resampling |
| 33347274 | Jain et al. 2021, *Chem Res Toxicol*, doi 10.1021/acs.chemrestox.0c00511 | Bagging with stratified **under**-sampling on top of Mondrian conformal prediction | Under-sampling with CP |
| 42941928 | Farías-Abarca et al. 2026, *Int J Mol Sci*, doi 10.3390/ijms27209159 | Conformal prediction inside a classification cascade; "imbalanced" refers to covariates, not to a resampling remedy | Not a resampling design |

**The finding does not change.** None of the nine takes its calibration set after synthetic
oversampling. The two that resample at all under-sample the majority rather than interpolating
new minority points, which does not place synthetic relatives of training rows into calibration.
Millar et al. 2026 is direct outside evidence for Section 3.7: a marginal rule covering the
minority class at 16.9% where class-conditional calibration reaches 77.5%.
