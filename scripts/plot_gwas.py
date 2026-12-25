import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import chi2

def load_glm(path):
    df = pd.read_csv(path, sep='\t')
    df.columns = [c.lstrip('#') for c in df.columns]
    df = df.dropna(subset=['P']).copy()
    df['LOG10P'] = -np.log10(np.clip(df['P'].values, 1e-300, 1.0))
    chisq = chi2.isf(np.clip(df['P'].values, 1e-300, 1.0), df=1)
    lam = np.median(chisq) / chi2.ppf(0.5, df=1)
    n_hits = (df['P'] < 5e-8).sum()
    return df, lam, n_hits

d1, l1, h1 = load_glm('results/tables/gwas_causal.Y_causal.glm.linear')
d2, l2, h2 = load_glm('results/tables/gwas_conf_naive.Y_conf.glm.linear')
d3, l3, h3 = load_glm('results/tables/gwas_conf_adj.Y_conf.glm.linear')

print(f'Causal (PC-adjusted):      lambda_GC = {l1:.2f}, hits (p<5e-8) = {h1}')
print(f'Confounded (Naive, no PC): lambda_GC = {l2:.2f}, hits (p<5e-8) = {h2}')
print(f'Confounded (PC-adjusted):  lambda_GC = {l3:.2f}, hits (p<5e-8) = {h3}')

# Figure 5: 3-panel Manhattan plot
fig, axes = plt.subplots(3, 1, figsize=(9.5, 7.2), dpi=180, sharex=True)
panels = [
    (d1, f'A. Causal trait + PC1..5 covariates (lambda_GC={l1:.2f}, hits={h1})', '#377eb8'),
    (d2, f'B. Ancestry-confounded trait, NO covariates (lambda_GC={l2:.2f}, hits={h2})', '#e41a1c'),
    (d3, f'C. Ancestry-confounded trait + PC1..5 covariates (lambda_GC={l3:.2f}, hits={h3})', '#4daf4a'),
]
ymax = max(d1['LOG10P'].max(), d2['LOG10P'].max(), d3['LOG10P'].max()) + 2

for ax, (df, title, col) in zip(axes, panels):
    ax.scatter(df['POS'] / 1e6, df['LOG10P'], s=8, alpha=0.75, c=col)
    ax.axhline(-np.log10(5e-8), color='black', linestyle='--', linewidth=0.9)
    ax.set_ylabel('-log10(P)')
    ax.set_ylim(0, ymax)
    ax.set_title(title, fontsize=9.5, loc='left')

axes[-1].set_xlabel('Chromosome 22 position (Mb, GRCh37)')
plt.tight_layout()
plt.savefig('results/figures/gwas_manhattan.png')
print('Saved results/figures/gwas_manhattan.png')

# Figure 6: QQ plot
fig, ax = plt.subplots(figsize=(5.8, 5.5), dpi=180)
for df, label, col in [
    (d1, f'Causal + PC1..5 (lambda={l1:.2f})', '#377eb8'),
    (d2, f'Confounded naive (lambda={l2:.2f})', '#e41a1c'),
    (d3, f'Confounded + PC1..5 (lambda={l3:.2f})', '#4daf4a'),
]:
    obs = np.sort(df['LOG10P'].values)[::-1]
    exp = -np.log10((np.arange(1, len(obs) + 1) - 0.5) / len(obs))
    ax.scatter(exp, obs, s=10, alpha=0.75, label=label, c=col)

lim = max(exp.max(), ymax)
ax.plot([0, lim], [0, lim], color='black', linestyle='--', linewidth=0.9)
ax.set_xlabel('Expected -log10(P)')
ax.set_ylabel('Observed -log10(P)')
ax.set_title('Simulated GWAS QQ plot: effect of PC adjustment')
ax.legend(frameon=False, fontsize=8.5)
plt.tight_layout()
plt.savefig('results/figures/gwas_qq.png')
print('Saved results/figures/gwas_qq.png')
