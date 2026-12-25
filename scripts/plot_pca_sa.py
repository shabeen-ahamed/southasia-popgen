import pandas as pd
import matplotlib.pyplot as plt

ev = pd.read_csv('results/tables/chr22_sas_pca.eigenvec', sep='\t')
ev.columns = [c.lstrip('#') for c in ev.columns]
meta = pd.read_csv('metadata/pop_8pops.tsv', sep='\t')
meta.columns = [c.lstrip('#') for c in meta.columns]
df = ev.merge(meta, on='IID')

evals = [float(x) for x in open('results/tables/chr22_sas_pca.eigenval')]
pve = [100 * x / sum(evals) for x in evals]

pal = {
    'GIH': '#e41a1c', 'PJL': '#ff7f00', 'BEB': '#984ea3',
    'STU': '#377eb8', 'ITU': '#4daf4a'
}

fig, ax = plt.subplots(figsize=(7.0, 5.2), dpi=180)
for pop in ['PJL', 'GIH', 'ITU', 'STU', 'BEB']:
    sub = df[df['POP'] == pop]
    ax.scatter(sub['PC1'], sub['PC2'], s=28, alpha=0.82,
               label=f'{pop} (n={len(sub)})', c=pal[pop])

ax.set_xlabel(f'SAS-only PC1 ({pve[0]:.1f}% of top-10 variance)')
ax.set_ylabel(f'SAS-only PC2 ({pve[1]:.1f}% of top-10 variance)')
ax.set_title('South-Asia-only zoom PCA (chr22, n=489)')
ax.legend(frameon=False, fontsize=9)
plt.tight_layout()
plt.savefig('results/figures/pca_southasia.png')
print('Saved results/figures/pca_southasia.png')
print(df.groupby('POP')[['PC1', 'PC2']].mean().round(4))
