"""Test statistics drawn on the box plots of Figs 2, 3c and 4a (figures/final/data/box_tests.csv).

Fig 2   per pipeline, every pair of methods: Wilcoxon signed-rank test paired by study, two-sided (the papers' test for
        paired AUROC comparisons; reproduces their p = 0.24 and 0.39), Holm-adjusted within pipeline (p_adj); the figure
        draws the pairs with p_adj <= 0.05.
Fig 3c  cases vs controls, checkGM-FO (genera) and checkGM-WI: Mann-Whitney U, two-sided (the AUROC is U / n1 n2).
Fig 4ab 65+ vs 18-39, checkGM-FO (genera) and checkGM-WI: van Elteren test (Wilcoxon-Mann-Whitney stratified by study), two-sided,
        as for the features of panels b and c.
"""
import os, sys
import numpy as np, pandas as pd
from itertools import combinations
from scipy.stats import wilcoxon, mannwhitneyu
from statsmodels.stats.multitest import multipletests
P = (os.environ.get("CHECKGM_PROJECT") or "/home/classes/bios/270/khoa/meta2/project").rstrip("/")
sys.path.insert(0, "/home/classes/bios/270/khoa/meta2/Meta2/checkgm/src")
from checkgm.compare import van_elteren
D = f"{P}/figures/final/data"
rows = []
ps = pd.read_csv(f"{D}/fig2_perstudy_auroc.csv")
for pl, g in ps.groupby("pipeline"):
    w = g.pivot(index="study", columns="method", values="auroc")
    pr = []
    for a, b in combinations(w.columns, 2):
        r = wilcoxon(w[a], w[b])
        pr.append(dict(figure="fig2", panel=pl, a=a, b=b, test="Wilcoxon signed-rank, paired by study",
                       n=len(w), stat=r.statistic, p=r.pvalue, n_a_higher=int((w[a] > w[b]).sum())))
    adj = multipletests([x["p"] for x in pr], method="holm")[1]
    rows += [dict(x, p_adj=q) for x, q in zip(pr, adj)]
s3 = pd.read_csv(f"{D}/fig3_samples.csv")
for col in ("frac_outside_genus", "dev_score"):
    a, b = s3.loc[s3.group == "case", col], s3.loc[s3.group == "control", col]
    r = mannwhitneyu(a, b, alternative="two-sided")
    rows.append(dict(figure="fig3", panel="c", a="cases", b="controls", metric=col, test="Mann-Whitney U", n=len(a) + len(b),
                     stat=r.statistic, p=r.pvalue))
s4 = pd.read_csv(f"{D}/fig4_samples.csv").query("layer == 'genera'").dropna(subset=["frac_outside"])
z, p = van_elteren(s4.frac_outside.to_numpy(), (s4.group == "65+").to_numpy(), s4.study.to_numpy())
rows.append(dict(figure="fig4", panel="a", a="65+", b="18-39", metric="frac_outside", test="van Elteren, stratified by study",
                 n=len(s4), stat=z, p=p))
s4w = pd.read_csv(f"{D}/fig4_samples.csv").query("layer == 'species'").dropna(subset=["deviation_score"])
z, p = van_elteren(-s4w.deviation_score.to_numpy(), (s4w.group == "65+").to_numpy(), s4w.study.to_numpy())   # checkGM-WI
rows.append(dict(figure="fig4", panel="b", a="65+", b="18-39", metric="checkGM-WI", test="van Elteren, stratified by study",
                 n=len(s4w), stat=z, p=p))
# checkGM-WI = -score of the shipped assembly model: Hadza against the US participants of their study and the other
# reference adults; the controls the model was fitted on are left out (their scores are in-sample)
s5 = pd.read_csv(f"{D}/fig5_score.csv")
s5 = s5[~s5["sample"].isin(set(pd.read_csv(f"{P}/results/s20/wi_percentile_samples_assembly.csv").analysis_id))]
for other in ("other adults", "US, same study"):
    a, b = -s5.loc[s5.group == "Hadza", "score"], -s5.loc[s5.group == other, "score"]
    r = mannwhitneyu(a, b, alternative="two-sided")
    rows.append(dict(figure="fig5", panel="b", a="Hadza", b=other, metric="checkGM-WI", test="Mann-Whitney U", n=len(a) + len(b), stat=r.statistic, p=r.pvalue))
T = pd.DataFrame(rows); T.to_csv(f"{D}/box_tests.csv", index=False); print(T.to_string(index=False))
