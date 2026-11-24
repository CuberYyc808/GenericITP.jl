"""python3 dev/build_master_table.py data/dataset_kerr_separatrix_gsn.dat data/separatrix_fluxes.csv [data/separatrix_fluxes_bad.tsv]

Master table (totals inf+hor on the grid nodes) from dataset_kerr_separatrix_gsn.dat. Gaps (missing grid points) are filled
by interpolation along d within their (cell, e) line and flagged with tol = filled; a spin node of the high-spin prograde
patch is filled first along a (from the patch nodes 0.950213 ... 0.99 at the same x, e, d) and dropped only if a node has no data."""
import sys, numpy as np, pandas as pd, math

def dc(d): return 0.0 if d <= 0 else 1 / (math.log(1 / d) + 5)
def bary(X, Y, t):
    X = np.asarray(X, float); Y = np.asarray(Y, float)
    k = np.where(np.abs(X - t) <= 1e-13)[0]
    if len(k): return Y[k[0]]
    w = np.array([1 / np.prod([X[j] - X[i] for i in range(len(X)) if i != j]) for j in range(len(X))])
    c = w / (t - X); return (c @ Y) / c.sum()
src, out = sys.argv[1], sys.argv[2]
cols=['a','p','e','x','E_inf','E_hor','Lz_inf','Lz_hor','Q_inf','Q_hor','total_modes','cost','branch','e_grid','d','p_sep','kind','tol','GSN','batch']
D=pd.read_csv(src,sep='\t',names=cols)
D['Edot']=D.E_inf+D.E_hor; D['Ldot']=D.Lz_inf+D.Lz_hor; D['Qdot']=D.Q_inf+D.Q_hor
DN=[0,1e-4,3e-4,1e-3,3e-3,0.01,0.03,0.05,0.1,0.15,0.2,0.3,0.5,1.0]
EN=[0.0,0.000637,0.00958,0.043754,0.119511,0.241077,0.393788,0.545862,0.658484,0.700067,0.747699,0.847665,0.9]
D=D[D.e_grid.round(6).isin(EN)&D.d.isin(DN)]
if len(sys.argv) > 3:   # points flagged by dev/find_bad_points.py are treated as missing
    Bd = pd.read_csv(sys.argv[3], sep='\t')
    badkeys = set(zip(Bd.branch, Bd.a.round(6), Bd.x.round(6), Bd.e_grid.round(6), Bd.d))
    keep = [(b, round(a, 6), round(x, 6), round(e, 6), d) not in badkeys for b, a, x, e, d in zip(D.branch, D.a, D.x, D.e_grid, D.d)]
    print('excluded as bad:', len(D) - sum(keep)); D = D[keep]
cells=D[['branch','a','x']].drop_duplicates()
rows=[]; nfill=0; efill=0; dropped=[]
hp=[0.966563,0.985047,0.99]
HPN=[0.950213]+hp
raw={}
for r in D[(D.branch=='P')&(D.a>0.95)].itertuples():
    raw[(round(r.a,6),round(r.x,6),round(r.e_grid,6),r.d)]=(r.Edot,r.Ldot,r.Qdot)
afill=0
def a_fill(a,x,e,d):
    av=[(aa,raw[(aa,round(x,6),e,d)]) for aa in HPN if aa!=round(a,6) and (aa,round(x,6),e,d) in raw]
    if len(av)<3: return None
    U=[-math.log(1-aa) for aa,_ in av]; u=-math.log(1-a)
    E=math.exp(bary(U,[math.log(abs(v[0])) for _,v in av],u))
    return [E, bary(U,[v[1]/v[0] for _,v in av],u)*E, bary(U,[v[2] for _,v in av],u)]
for _,c in cells.iterrows():
    C=D[(D.branch==c.branch)&(D.a==c.a)&(D.x==c.x)]
    lines={e:C[C.e_grid.round(6)==e].set_index('d') for e in EN}
    for e in EN:
        L=lines[e]; have=[d for d in DN if d in L.index]
        for d in DN:
            if d in L.index:
                r=L.loc[d]; rows.append((c.branch,c.a,c.x,e,d,r.Edot,r.Ldot,r.Qdot,r.tol)); continue
            k=DN.index(d)
            va=a_fill(c.a,c.x,e,d) if (c.branch=='P' and c.a>0.951) else None
            if va is not None:
                rows.append((c.branch,c.a,c.x,e,d,*va,'filled')); afill+=1; continue
            if len(have)>=len(DN)-3 and 0<k<len(DN)-1 and DN[k-1] in L.index and DN[k+1] in L.index:
                X=[dc(t) for t in have]
                v=[bary(X,[L.loc[t][q] for t in have],dc(d)) for q in ('Edot','Ldot','Qdot')]; nfill+=1
            elif d==0:   # F_u along e: ln E, L/E, Q over the 4 nearest e lines with F_u, in sqrt(e)
                av=[ee for ee in EN if 0 in lines[ee].index]
                near=sorted(av,key=lambda ee:abs(ee**0.5-e**0.5))[:4]
                X=[ee**0.5 for ee in near]
                E=math.exp(bary(X,[math.log(abs(lines[ee].loc[0].Edot)) for ee in near],e**0.5))
                v=[E,bary(X,[lines[ee].loc[0].Ldot/lines[ee].loc[0].Edot for ee in near],e**0.5)*E,bary(X,[lines[ee].loc[0].Qdot for ee in near],e**0.5)]
                efill+=1
            else:   # shape along e: ratio to the nearest present d node of this line, interpolated in sqrt(e) over 4 lines
                dr=min(have,key=lambda t:abs(dc(t)-dc(d)))
                av=[ee for ee in EN if ee!=e and d in lines[ee].index and dr in lines[ee].index]
                near=sorted(av,key=lambda ee:abs(ee**0.5-e**0.5))[:4]
                X=[ee**0.5 for ee in near]; v=[]
                for q in ('Edot','Ldot','Qdot'):
                    ref=L.loc[dr][q]
                    if ref==0: v.append(0.0); continue
                    rat=bary(X,[lines[ee].loc[d][q]/lines[ee].loc[dr][q] if lines[ee].loc[dr][q]!=0 else 1.0 for ee in near],e**0.5)
                    v.append(rat*ref)
                efill+=1
            rows.append((c.branch,c.a,c.x,e,d,*v,'filled'))
M=pd.DataFrame(rows,columns=['branch','a','x','e','d','Edot','Ldot','Qdot','tol'])
# completeness per cell: drop incomplete cells; drop a high-spin prograde node unless all its cells are complete
cnt=M.groupby(['branch','a','x']).size()
inc=cnt[cnt<len(EN)*len(DN)]
for (br,a,x),n in inc.items(): dropped.append((br,a,x,'cell',n))
M=M.set_index(['branch','a','x']).drop(index=inc.index).reset_index()
for a in hp:
    n=M[(M.branch=='P')&(np.isclose(M.a,a))].groupby('x').size()
    if len(n)<12: M=M[~((M.branch=='P')&np.isclose(M.a,a))]; dropped.append(('P',a,'node',len(n)))
# the high-spin patch is usable only with all three nodes
if any(not ((M.branch=='P')&np.isclose(M.a,a)).any() for a in hp):
    M=M[~((M.branch=='P')&(M.a>0.951))]
M=M.sort_values(['branch','a','x','e','d'])
with open(out,'w') as f:
    f.write('# Orbit-averaged GSN fluxes (infinity + horizon) near the separatrix, master table built from dataset_kerr_separatrix_gsn.dat\n')
    f.write('# (see README_separatrix_fluxes.md). branch P prograde, R retrograde, Z a = 0 (x = 1); d = p - p_sep(a, e, x), d = 0 is the unstable spherical orbit (F_u).\n')
    f.write('# tol = filled marks a missing grid point filled by interpolation along d (provisional).\n')
    f.write('branch,a,x,e,d,Edot,Ldot,Qdot,tol\n')
    for r in M.itertuples(index=False):
        f.write(f"{r.branch},{r.a:.6f},{r.x:.6f},{r.e:.6f},{r.d:g},{r.Edot!r},{r.Ldot!r},{r.Qdot!r},{r.tol}\n")
print('rows',len(M),'filled d',nfill,'filled e',efill,'filled a',afill,'cells',M.groupby(['branch','a','x']).ngroups,'P a nodes',sorted(M[M.branch=='P'].a.unique()))
print('dropped',dropped[:20], len(dropped))
