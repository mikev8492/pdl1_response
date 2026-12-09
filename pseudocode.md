# Pseudocode: `notebooks/pdl1_response.ipynb`

A section-by-section walkthrough of the analysis notebook. Section numbers match the notebook headings.
Data files come from `download_data.py` (see the README).

**Notation**
- `X` is a samples × genes matrix; `y` is the response vector (1 = responder, 0 = nonresponder).
- `fit(...)` learns parameters from data; `transform(...)` applies them.
- Anything inside a `Pipeline` is fit on training folds only.

---

## 1. Setup

```
import numpy, pandas, matplotlib, seaborn, scikit-learn
RANDOM_STATE ← 42; seed numpy with it

ROOT ← current folder if it contains data/, else its parent
create results/figures and results/tables if missing

import download_data                       # file names + MSigDB version live there
IF any file in download_data.REQUIRED_FILES is missing:
    STOP with "run python download_data.py"

set plot style; define colorblind-safe colors for responder/nonresponder and each model
VERSIONS ← {python, platform, numpy, pandas, scikit-learn, matplotlib, seaborn}
print VERSIONS
```

## 2. Data loading and quality checks

```
counts   ← read imvigor210_counts.csv          # 31,286 genes × 348 samples, index = Entrez ID
clinical ← read imvigor210_clinical.csv        # 348 samples × clinical variables

ASSERT counts.columns == clinical.index        # same samples, same order

report: shape, number of missing values, number of negative values,
        whether all values are integers, min/max, genes with zero counts everywhere
→ conclusion: values are RAW COUNTS (instructor feedback 1)

missing_table ← for key clinical columns: count and % missing
dup_ids ← patient IDs (ANONPT_ID) that appear more than once
show dup_ids                                   # patient 10285: two samples, both not evaluable
```

## 3. Outcome definition and distribution

```
RESPONSE_MAP ← {"CR/PR": 1, "SD/PD": 0}
clin  ← clinical rows whose binaryResponse is in RESPONSE_MAP   # drops 50 "NE"/NA samples
y_all ← map clin.binaryResponse through RESPONSE_MAP            # 298 patients: 68 × 1, 230 × 0

ASSERT every patient ID in clin is unique      # one sample per patient → no patient leakage

FIGURE 1: (a) bar chart of responders vs nonresponders with %
          (b) bar chart of best overall response CR, PR, SD, PD, NE for all 348 samples
```

## 4. Immune gene panel and normalization

### 4.1 Hallmark gene panel

```
hallmark       ← read_gmt(HALLMARK_FILE)        # {set name: [Entrez IDs]}
ENTREZ→SYMBOL  ← from NCBI gene_info (GeneID, Symbol columns)

SELECTED_SETS ← {IFN-γ response, IFN-α response, inflammatory response,
                 allograft rejection (adaptive immune), IL6-JAK-STAT3, TGF-β}
ASSERT all selected sets exist in the GMT

FOR each selected set:
    record: genes in set, genes also present in counts
union     ← union of all genes in the selected sets          # removes duplicates
panel_ids ← union ∩ genes in counts, sorted
save gene_panel_summary.csv (per-set counts + total + deduplicated + matched)

FOR each panel gene:
    hallmark_sets[gene] ← which selected sets contain it
    feature name ← gene symbol (or "ENTREZ_<id>" if unmapped; add id if symbol repeats)
save gene_panel_features.csv
```

The panel uses no labels or expression values, so it can be built before the split.

### 4.2 Normalization

```
lib_size[s] ← sum of counts over ALL genes in sample s
log_cpm     ← log2( counts / lib_size × 1,000,000 + 1 )      # each sample uses only its own counts

X_all ← log_cpm restricted to panel genes and labeled patients, transposed to samples × genes
ASSERT X_all rows align with y_all
```

The provided DESeq2 `sizeFactor` is not used, because it was estimated from all samples, including the future test set.

## 5. Development / test split

```
X_dev, X_test, y_dev, y_test ← train_test_split(X_all, y_all,
                                   test_size = 0.20, stratify = y_all, random_state = 42)
ASSERT no patient ID appears in both sets
save split_summary.csv (size, responders, rate per set) and test_set_samples.csv
DEV_PREVALENCE ← mean(y_dev)                    # ≈ 0.23, the "no-skill" AP

# X_test / y_test are not touched again until Section 12
```

## 6. Exploratory analysis (development set only)

```
FIGURE 2: (a) box + strip plot of log10(library size) by response     # technical confounder check
          (b) PCA: fit [StandardScaler → PCA(2)] on X_dev; scatter PC1 vs PC2 colored by response
print mean PC1 for responders vs nonresponders

markers ← CD274, CD8A, GZMB, PRF1, CXCL9, IFNG, TGFB1, FAP  (taken from log_cpm of all genes)
FIGURE 3: one box plot per marker, expression by response

FOR column in [IC.Level, Immune.phenotype]:
    responder rate and n per group (development patients)
FIGURE 4: bar charts of responder rate per group, dashed line = overall rate
```

### 6.1 Low-expression threshold

```
MIN_MEAN_LOGCPM ← 1.0
gene_means ← mean log-CPM of each panel gene over X_dev
FIGURE 5: histogram of gene_means with the threshold line
print how many genes pass on the full development set
```

The threshold is applied inside the pipeline (Section 7), so it is re-fit within each fold.

## 7. Leakage-free preprocessing pipelines

```
CLASS MeanExpressionFilter(min_mean):
    fit(X):       mask ← column means of X ≥ min_mean        # learned on training data only
                  ERROR if no gene passes
    transform(X): return columns of X where mask is true
    get_feature_names_out: names of kept columns

FUNCTION build_pipeline(model, scale = true, select_k = none):
    steps ← [MeanExpressionFilter(1.0)]
    IF scale:      add StandardScaler                 # LR and MLP; skipped for random forest
    IF select_k:   add SelectKBest(ANOVA F-test, k)   # Experiment 1 only
    add model
    RETURN Pipeline(steps)
```

## 8. Model development and hyperparameter tuning

```
CV      ← StratifiedKFold(5 folds, shuffle, random_state 42)   # one object shared by everything
PRIMARY ← "average_precision"
SCORING ← {average_precision, roc_auc, balanced_accuracy, precision, recall, f1}

MODEL_SPECS ← {
  Majority baseline:   DummyClassifier(most_frequent)
  Logistic regression: build_pipeline(LogisticRegression(L2, class_weight=balanced))
                       grid C ∈ 10^-4 … 10^2 (13 values)
  Random forest:       build_pipeline(RandomForest(class_weight=balanced), scale = false)
                       grid n_estimators ∈ {300, 500}, max_depth ∈ {2, 3, 5, 8, None},
                            min_samples_leaf ∈ {1, 3, 5}
  MLP:                 build_pipeline(MLPClassifier(lbfgs solver, max_iter 2000))
                       grid hidden_layer_sizes ∈ {(4), (8), (16), (32)}, alpha ∈ {0.01, 0.1, 1, 10, 100}
}
save hyperparameter_grids.csv

FUNCTION run_grid(name, pipeline, grid):
    gs ← GridSearchCV(pipeline, grid, scoring = SCORING, refit = PRIMARY, cv = CV,
                      return_train_score = true)
    record every warning raised while gs.fit(X_dev, y_dev)     # e.g. ConvergenceWarning
    WARNING_LOG[name] ← counts of each warning type
    print configs tried, time, best CV AP, warnings
    RETURN gs                       # refit=PRIMARY → best config already refit on all of X_dev

searches ← run_grid for every model in MODEL_SPECS
best_params table → best_hyperparameters.csv
```

## 9. Cross-validation model comparison

```
FUNCTION fold_scores(gs, metric, split):
    RETURN the 5 per-fold scores of the best configuration

FOR each model:
    FOR each metric: mean and SD (ddof = 1) of the 5 validation-fold scores
    mean training AP
TABLE 1 ← "mean ± SD" for each model × metric, plus training AP   → table1_cv_comparison.csv

FIGURE 6: per-fold AP points for each model, diamond = mean ± SD, dashed line = prevalence
```

### 9.1 Preferred model (decided before the test set is used)

```
ORDER ← [Logistic regression, Random forest, MLP]        # simplest → most complex
best   ← model with the highest mean CV AP
cutoff ← mean AP(best) − SD(best) / √5                   # one standard error
PREFERRED ← first model in ORDER whose mean AP ≥ cutoff
save preferred_model.json
```

## 10. Model complexity and overfitting (development set only)

```
FUNCTION complexity_curve(pipeline, parameter, values):
    FOR v in values:
        set parameter = v
        cross_validate on X_dev with CV, scoring = AP, return train scores
        record train mean/SD, CV mean/SD, gap = train − CV
    RETURN table

FUNCTION plot_complexity(table, x, ...):
    plot training and CV AP (±SD bands) against x, dashed line = no-skill AP
```

### Experiment 1: number of gene predictors

```
n_filtered ← genes passing MeanExpressionFilter on X_dev
k_values   ← [5, 10, 25, 50, 100, 200, 300, 400] kept only if < 0.9 × n_filtered, then "all"
best_C     ← tuned C from the logistic regression search
pipeline   ← filter → scale → SelectKBest(k) → LogisticRegression(C = best_C)
exp1 ← complexity_curve(pipeline, "select__k", k_values)        # selection re-fit inside each fold
FIGURE 7 (log x-axis) and experiment1_n_features.csv
```

### Experiment 2: random forest depth

```
pipeline ← filter → RandomForest(tuned n_estimators, tuned min_samples_leaf)
exp2 ← complexity_curve(pipeline, "model__max_depth", [1, 2, 3, 4, 6, 8, 12, None])
FIGURE 8 and experiment2_rf_depth.csv
```

### Supplementary: logistic regression regularization

```
take train and CV AP for every C directly from the Section 8 grid search results
FIGURE S1 (log x-axis) and supplementary_lr_regularization.csv
```

## 11. Classification thresholds (development data only)

```
FUNCTION best_threshold(y, p):
    RETURN the candidate t (each unique p) that maximizes balanced accuracy of (p ≥ t)

FOR each model:
    oof_proba ← cross_val_predict(copy of tuned pipeline, X_dev, y_dev, CV, predict_proba)
    THRESHOLD ← 0.5 for the majority baseline, else best_threshold(y_dev, oof_proba)
table of threshold, out-of-fold balanced accuracy, out-of-fold AP → thresholds_dev_oof.csv
```

## 12. Held-out test evaluation (run once)

```
print PREFERRED                                           # fixed in Section 9.1

FUNCTION bootstrap_ci(y, scores, metric, 2000 resamples, seed 42):
    resample test patients with replacement; skip resamples with only one class
    RETURN 2.5th and 97.5th percentiles of the metric

FOR each model:
    p    ← tuned model.predict_proba(X_test)
    pred ← p ≥ THRESHOLD[model]
    record AP (+ 95% CI), ROC AUC (+ 95% CI), balanced accuracy, precision, recall, F1, threshold
TABLE 2 → table2_test_results.csv
CV-vs-test AP table → cv_vs_test_ap.csv

FIGURE 9:  (a) ROC curves, (b) precision–recall curves; preferred model drawn bold
FIGURE 10: confusion matrix per model at its threshold
```

## 13. Model interpretation

### 13.1 Logistic regression coefficients

```
lr ← tuned logistic regression pipeline (fit on all of X_dev)
kept ← genes that passed its filter
coef ← lr coefficients, indexed by kept genes, joined with Hallmark sets, sorted by |coef|
save lr_coefficients.csv
FIGURE 11: top 20 coefficients; orange = higher in responders, blue = lower
```

### 13.2 Permutation importance on development folds

```
FUNCTION cv_permutation_importance(tuned pipeline):
    FOR each (train, validation) fold in CV:
        refit a copy of the pipeline on the training fold
        importance ← permutation_importance(model, validation fold, scoring = AP, 10 shuffles)
    RETURN per gene: mean importance, SD across folds, number of folds with importance > 0

FOR model in [Logistic regression, Random forest, MLP]:
    perm[model] ← cv_permutation_importance(model) → permutation_importance_<model>.csv
FIGURE 12: top 15 genes per model with SD error bars
```

### 13.3 Consensus genes

```
rank genes within each model by mean permutation importance
consensus ← mean rank across the 3 models, joined with LR coefficient and Hallmark sets
direction ← "higher in responders" if LR coef > 0, "lower" if < 0, "filtered out" if absent
TOP_GENES ← 20 best mean ranks → consensus_gene_ranking.csv

FIGURE 13: (a) Spearman correlation heatmap of TOP_GENES on X_dev     # redundancy
           (b) fraction of top-30 genes vs full panel in each Hallmark set
```

### 13.4–13.7 Discussion

Markdown only: model comparison table, biological discussion, limitations and next steps, to be filled in after running.

## 14. Reproducibility record

```
run_record ← {random_state, VERSIONS, data counts and file names, split sizes, CV setup,
              primary metric, filter threshold, best hyperparameters, PREFERRED,
              THRESHOLDS, WARNING_LOG}
save results/run_record.json and print it
```
