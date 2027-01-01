# The calibration set in Ding et al. (2026) is built from SMOTE-balanced data

Source: github.com/15125402725/main at commit 46f51e009d8f3a84473327c0aaf088b8b2cef7a4
("Update RF.py", 2026-05-13), cloned 2026-12-29 (not redistributed here). That commit is the
repository head and its most recent: nothing has been pushed since 2026-05-13, so the clone
date and the commit pin the same snapshot.
Identical in all three conformal scripts: `RFSCP.py`, `XGBSCP.py`, `SVMSCP.py`.

```python
X_train, X_test, y_train, y_test = train_test_split(
    X, y, test_size=self.test_size, stratify=y, random_state=self.random_state)

smote = SMOTE(random_state=self.random_state)
X_res, y_res = smote.fit_resample(X_train, y_train)      # <-- balance first

n = len(X_res)
idx = np.random.RandomState(self.random_state).permutation(n)
split_idx = n // 2
X_train, X_cal = X_res[idx[:split_idx]], X_res[idx[split_idx:]]   # <-- then carve out calibration
y_train, y_cal = y_res[idx[:split_idx]], y_res[idx[split_idx:]]
```

The comment in `XGBSCP.py` states it outright: the second split divides the post-SMOTE data
into a training subset and a calibration set.

## Why this matters

The test split is taken before SMOTE, so the test set is clean. The calibration set is not:
it is drawn from the balanced pool and therefore contains synthetic minority points.
Split conformal needs calibration and test data to be exchangeable. Synthetic points are
interpolations between minority neighbours whose parents sit in the training half, so the
model scores them as easier than real cases, the nonconformity scores are too small, the
quantile q-hat is too small, the prediction sets are too tight, and coverage on real test
data falls below nominal. Direction and magnitude both match the reported tables
(mean 92.71% against a 95% target).

## The paper says the opposite

- Algorithm 1 (p. 14): splits into train/test, then "All subsequent steps on D_train only to
  prevent data leakage", with nonconformity computed on the *filtered* (not balanced) calibration set.
- Table 5 (p. 19): scaling, SIS and SMOTE "were applied strictly within each training fold
  during cross-validation to prevent any data leakage to the calibration or test sets,
  ensuring the validity of the conformal prediction guarantees."
- Mathematical formulation (p. 11): "Balanced dataset D_balanced is randomly split into a
  proper training set D_train and a calibration set D_cal."

Only the third matches the released code. The paper is internally inconsistent, and the
code follows the leaky description.

## Other deviations worth reporting

- `calib_size` is a constructor argument (0.3, then 0.5 at the call site) but is never used:
  the split is hard-coded to `n // 2`.
- `class_weight='balanced'` is applied on top of SMOTE, so imbalance is corrected twice.
- The reported "95% confidence interval for coverage" is a bootstrap over calibration scores,
  not the exact Beta-Binomial distribution of the empirical coverage (Marques 2025, Thm 1).
- The quantile itself is correct: `k = min(ceil((1-alpha)(n+1)), n)`, then the k-th order statistic.

## What to run next

Re-run each script twice on the same data: as released, and with the calibration split taken
from the real training portion before SMOTE. Report marginal coverage, per-class coverage,
empty-set rate and q-hat for both. The gap between them is the paper's first figure.
