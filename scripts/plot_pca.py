import pandas as pd
import matplotlib.pyplot as plt

ev = pd.read_csv('results/tables/chr22_pca.eigenvec', sep='\t')
ev.columns = [c.lstrip('#') for c in ev.columns]
meta = pd.read_csv('metadata/pop_8pops.tsv', sep='\t')
meta.columns = [c.lstrip('#') for c in meta.columns]
df = ev.merge(meta, on='IID')

evals = [float(x) for x in open('results/tables/chr22_pca.eigenval')]
pve = [100 * x / sum(evals) for x in evals]

pal = {
    'GIH': '#e41a1c', 'PJL': '#ff7f00', 'BEB': '#984ea3',
    'STU': '#377eb8', 'ITU': '#4daf4a',
    'YRI': '#222222', 'CEU': '#a65628', 'CHB': '#f781bf'
}

fig, ax = plt.subplots(figsize=(7.5, 5.5), dpi=180)
for pop in ['YRI', 'CEU', 'CHB', 'GIH', 'PJL', 'BEB', 'STU', 'ITU']:
    sub = df[df['POP'] == pop]
    ax.scatter(
        sub['PC1'], sub['PC2'],
        s=22 if pop in {'YRI', 'CEU', 'CHB'} else 28,
        alpha=0.8, label=f'{pop} (n={len(sub)})', c=pal[pop]
    )

ax.set_xlabel(f'PC1 ({pve[0]:.1f}% of top-10 variance)')
ax.set_ylabel(f'PC2 ({pve[1]:.1f}% of top-10 variance)')
ax.set_title('1000 Genomes Phase 3 (chr22, 6,764 LD-pruned SNPs): 8 populations')
ax.legend(frameon=False, fontsize=8, ncol=2)
plt.tight_layout()
plt.savefig('results/figures/pca_8pops.png')
print('Saved results/figures/pca_8pops.png')
