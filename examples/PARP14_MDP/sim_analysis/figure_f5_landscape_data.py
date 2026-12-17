#!/usr/bin/env python
"""Figure 5, step 2: PCA + per-state geometry from the clustering output.

Run AFTER tica_pipeline/cluster_states.py has written
data/cluster_assignments_fl_full_go_pca_com.npz:

    cluster_states.py --set fl_full_go --features com --reduce pca \\
        --rep-mode spread --k 5 --frame-stride 10 --workers 5

PCA is taken on the 55 centre-to-centre distances in nm, NOT z-scored: these
are all the same physical quantity, and z-scoring upweights the small
separations arbitrarily. Rg of the 11 domain centres is exact from the same
distances, Rg^2 = sum_ij d_ij^2 / N^2.

Env: miniconda3/envs/CALVADOS (needs sklearn + numpy).
"""

import numpy as np, os, sys
from sklearn.decomposition import PCA
B = '/home/sbali/CALVADOS/examples/PARP14_MDP'
d = np.load(os.path.join(B, 'data/cluster_assignments_fl_full_go_pca_com.npz'),
            allow_pickle=True)
X, lab = d['X_raw'], d['labels']
DOM = ['RRM1','RRM2','RRM3','KH1-KH6','KH7a','MD1L1','MD2','MD3','KHb-KH8','WWE','ART']
pairs = [(a, b) for i, a in enumerate(DOM) for b in DOM[i+1:]]
assert len(pairs) == X.shape[1]
sep = np.array([abs(DOM.index(b) - DOM.index(a)) for a, b in pairs])
N = len(DOM)
rg = np.sqrt((X ** 2).sum(1) / (N * N))

Z = X - X.mean(0)
p = PCA(n_components=10, random_state=42).fit(Z)
Y = p.transform(Z); ev = p.explained_variance_ratio_

ks = sorted(set(lab.tolist()))
adj = [i for i, s in enumerate(sep) if s == 1]
adj_names = np.array(['%s|%s' % pairs[i] for i in adj])
adj_means = np.array([[X[lab == s, i].mean() for s in ks] for i in adj])
adj_a = np.array([pairs[i][0] for i in adj])
adj_b = np.array([pairs[i][1] for i in adj])

N_REP, PER = 5, 9800
np.savez(os.path.join(B, 'f4_analysis/f5_landscape_fl_full_go.npz'),
         Y=Y[:, :3].astype(np.float32), labels=lab, rg=rg.astype(np.float32),
         explained=ev.astype(np.float32),
         block=np.repeat(np.arange(N_REP), PER),
         states=np.array(ks),
         adj_names=adj_names, adj_means=adj_means.astype(np.float32),
         adj_a=adj_a, adj_b=adj_b)
print('wrote f5_landscape_fl_full_go.npz')
print('  adjacency rows:', len(adj_names))
for n, row in zip(adj_names, adj_means):
    print('   %-20s range %.2f nm' % (n, row.max() - row.min()))
print('  PC1 %.1f%%  PC2 %.1f%%  corr(PC1,Rg) %+.3f'
      % (100*ev[0], 100*ev[1], np.corrcoef(Y[:, 0], rg)[0, 1]))
