import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

pops = ['GIH', 'PJL', 'BEB', 'STU', 'ITU', 'CEU', 'CHB', 'YRI']
m = pd.DataFrame(0.0, index=pops, columns=pops)
df = pd.read_csv('results/tables/chr22_fst.fst.summary', sep='\t')
df.columns = [c.lstrip('#') for c in df.columns]

for _, r in df.iterrows():
    a, b, v = r['POP1'], r['POP2'], float(r['HUDSON_FST'])
    m.loc[a, b] = m.loc[b, a] = v

fig, ax = plt.subplots(figsize=(6.2, 5.4), dpi=180)
im = ax.imshow(m.values, cmap='YlOrRd', vmin=0, vmax=0.16)
ax.set_xticks(range(8)); ax.set_xticklabels(pops, rotation=45, ha='right')
ax.set_yticks(range(8)); ax.set_yticklabels(pops)

for i in range(8):
    for j in range(8):
        val = m.values[i, j]
        ax.text(j, i, f'{val:.3f}', ha='center', va='center',
                fontsize=7.5, color='white' if val > 0.09 else 'black')

plt.colorbar(im, ax=ax, label='Hudson Fst (chr22, 6,764 SNPs)')
ax.set_title('Pairwise Hudson Fst across 8 populations')
plt.tight_layout()
plt.savefig('results/figures/fst_heatmap.png')
print('Saved results/figures/fst_heatmap.png')
