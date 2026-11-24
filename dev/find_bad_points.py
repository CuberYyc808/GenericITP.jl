"""python3 dev/find_bad_points.py data/dataset_kerr_separatrix_gsn.dat data/separatrix_fluxes_bad.tsv

Grid points whose GSN result is inconsistent: |E_hor/E_inf| > 0.3 or E_inf <= 0, or E_inf jumping along d (log residual
against a local cubic through its neighbours > 0.15, removed one at a time). The master table treats them as missing."""
import pandas as pd, numpy as np, math, sys

def dc(d): return 0.0 if d <= 0 else 1 / (math.log(1 / d) + 5)
def bary(X, Y, t):
    X = np.asarray(X, float); Y = np.asarray(Y, float)
    k = np.where(np.abs(X - t) <= 1e-13)[0]
    if len(k): return Y[k[0]]
    w = np.array([1 / np.prod([X[j] - X[i] for i in range(len(X)) if i != j]) for j in range(len(X))])
    c = w / (t - X); return (c @ Y) / c.sum()
cols=['a','p','e','x','E_inf','E_hor','Lz_inf','Lz_hor','Q_inf','Q_hor','total_modes','cost','branch','e_grid','d','p_sep','kind','tol','GSN','batch']
D=pd.read_csv(sys.argv[1],sep='\t',names=cols)
D['hr']=D.E_hor/D.E_inf
bad={i:'horizon flux |E_hor/E_inf| > 0.3 or E_inf <= 0' for i in D.index[(D.hr.abs()>0.3)|(D.E_inf<=0)]}
for key,G0 in D.groupby(['branch','a','x','e_grid']):
    while True:
        G=G0[~G0.index.isin(bad)].sort_values('d'); dd=list(G.d); EE=list(np.log(G.E_inf)); idx=list(G.index); worst=(0,None)
        for k in range(len(dd)):
            nb=[j for j in range(max(0,k-2),min(len(dd),k+3)) if j!=k]
            if len(nb)<3: continue
            r=abs(EE[k]-bary([dc(dd[j]) for j in nb],[EE[j] for j in nb],dc(dd[k])))
            if r>worst[0]: worst=(r,idx[k])
        if worst[0]>0.15: bad[worst[1]]='E_inf jump along d (%.2f in ln)'%worst[0]
        else: break
B=D.loc[sorted(bad)].copy(); B['reason']=[bad[i] for i in B.index]
B[['branch','a','x','e_grid','d','GSN','batch','reason']].to_csv(sys.argv[2],sep='\t',index=False)
print(len(B)); print(B[['branch','a','x','e_grid','d','E_inf','E_hor','GSN','reason']].to_string())
