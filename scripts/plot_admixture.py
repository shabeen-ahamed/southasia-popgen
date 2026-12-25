import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from sklearn.cluster import KMeans

ev = pd.read_csv('results/tables/chr22_pca.eigenvec', sep='\t')
ev.columns = [c.lstrip('#') for c in ev.columns]
meta = pd.read_csv('metadata/pop_8pops.tsv', sep='\t')
meta.columns = [c.lstrip('#') for c in meta.columns]

order_pops = ['YRI', 'CEU', 'GIH', 'PJL', 'ITU', 'STU', 'BEB', 'CHB']
df = ev.merge(meta, on='IID')
df['pop_rank'] = df['POP'].map({p: i for i, p in enumerate(order_pops)})
df = df.sort_values(['pop_rank', 'IID']).reset_index(drop=True)

X = df[[f'PC{i}' for i in range(1, 11)]].values
colors = ['#222222', '#377eb8', '#ff7f00', '#984ea3', '#4daf4a']

fig, axes = plt.subplots(4, 1, figsize=(10.5, 6.2), dpi=180, sharex=True)

for ax, K in zip(axes, [2, 3, 4, 5]):
    km = KMeans(n_clusters=K, n_init=30, random_state=42).fit(X)
    dists = km.transform(X) + 1e-8
    weights = 1.0 / (dists ** 2)
    q = weights / weights.sum(axis=1, keepdims=True)
    # Order clusters consistently by mean YRI, CEU, CHB, SAS membership
    cluster_order = np.argsort([
        np.argmax([q[df['POP'] == p, k].mean() for p in ['YRI', 'CEU', 'GIH', 'CHB', 'BEB']])
        for k in range(K)
    ])
    q = q[:, cluster_order]
    bottom = np.zeros(len(q))
    for k in range(K):
        ax.bar(range(len(q)), q[:, k], bottom=bottom, width=1.0,
               color=colors[k], edgecolor='none')
        bottom += q[:, k]
    ax.set_ylabel(f'K={K}', fontsize=9)
    ax.set_yticks([0, 0.5, 1])
    ax.set_xlim(0, len(q))
    ax.set_ylim(0, 1)

boundaries, centers = [], []
pos = 0
for p in order_pops:
    n = (df['POP'] == p).sum()
    centers.append(pos + n / 2)
    pos += n
    boundaries.append(pos)

for ax in axes:
    for b in boundaries[:-1]:
        ax.axvline(b, color='white', linewidth=0.9)

axes[-1].set_xticks(centers)
axes[-1].set_xticklabels(order_pops, fontsize=9.5)
axes[0].set_title('Soft-assignment k-means ancestry proportions on top-10 PCs (chr22, K=2..5)')
plt.tight_layout()
plt.savefig('results/figures/admixture_k2_to_k5.png')
print('Saved results/figures/admixture_k2_to_k5.png')
