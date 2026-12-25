import numpy as np
import pandas as pd
import subprocess

ev = pd.read_csv('results/tables/chr22_pca.eigenvec', sep='\t')
ev.columns = [c.lstrip('#') for c in ev.columns]
pvar = pd.read_csv('data/chr22_pruned.pvar', sep='\t', comment='#',
                   usecols=[0, 1, 2, 3, 4],
                   names=['CHROM', 'POS', 'ID', 'REF', 'ALT']).reset_index(drop=True)

causal_idx = len(pvar) // 2
causal_id = pvar.loc[causal_idx, 'ID']
causal_pos = pvar.loc[causal_idx, 'POS']
print(f'Planted causal SNP: {causal_id} at chr22:{causal_pos}')

subprocess.run([
    'plink2', '--pfile', 'data/chr22_pruned',
    '--snp', causal_id, '--export', 'A',
    '--out', 'data/causal_snp'
], check=True)

raw = pd.read_csv('data/causal_snp.raw', sep=r'\s+')
dosage_col = [c for c in raw.columns if c.startswith(causal_id)][0]
df = ev.merge(raw[['IID', dosage_col]], on='IID')

rng = np.random.default_rng(42)
g = df[dosage_col].values
g_std = (g - g.mean()) / g.std()

df['Y_causal'] = 0.65 * g_std + rng.normal(0, 1.0, len(df))

pc1_std = (df['PC1'] - df['PC1'].mean()) / df['PC1'].std()
pc2_std = (df['PC2'] - df['PC2'].mean()) / df['PC2'].std()
df['Y_conf'] = 0.85 * pc1_std - 0.55 * pc2_std + rng.normal(0, 1.0, len(df))

pheno = df[['IID', 'Y_causal', 'Y_conf']].rename(columns={'IID': '#IID'})
pheno.to_csv('data/sim_pheno.tsv', sep='\t', index=False)

covar = df[['IID', 'PC1', 'PC2', 'PC3', 'PC4', 'PC5']].rename(columns={'IID': '#IID'})
covar.to_csv('data/sim_covar.tsv', sep='\t', index=False)
print('Wrote data/sim_pheno.tsv and data/sim_covar.tsv')
