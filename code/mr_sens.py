import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)  # so sibling modules import under python3 -I
D = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else "data"
O = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else "out"
os.makedirs(O, exist_ok=True)
sys.argv = [sys.argv[0], D]  # mr.py reads its data directory from argv[1]
import sys
import sys, numpy as np, pandas as pd
import mr
from scipy import stats
def pca_ivw(bx,by,sy,R,thr=0.99):
    Phi=np.outer(bx/sy,bx/sy)*R
    w,v=np.linalg.eigh(Phi); idx=np.argsort(w)[::-1]; w,v=w[idx],v[:,idx]
    k=int(np.searchsorted(np.cumsum(w)/w.sum(),thr)+1)
    U=v[:,:k]*1.0
    bxs=(bx/sy**2)@U*0+U.T@(bx*sy**-2); bys=U.T@(by*sy**-2)
    Om=(np.outer(sy**-1,sy**-1)*R); Om=U.T@Om@U
    Wi=np.linalg.pinv(Om)
    est=(bxs@Wi@bys)/(bxs@Wi@bxs); se=np.sqrt(1/(bxs@Wi@bxs))
    res=bys-est*bxs; Q=res@Wi@res; df=k-1
    return est, se*max(1,np.sqrt(Q/max(df,1))), k
def show(lbl,e,s):
    print(f"   {lbl}: OR={np.exp(e):.3f} 98.3%CI {np.exp(e-mr.Z983*s):.3f}-{np.exp(e+mr.Z983*s):.3f} p={2*stats.norm.sf(abs(e/s)):.3g}")
for g in ["F11","F2","F10"]:
    print("==",g)
    x=mr.load_pqtl(g); ref,G=mr.load_ld(g); out=mr.load_mvp(g)
    # lead SNP Wald
    s=x[(x.eaf>0.01)&(x.eaf<0.99)].sort_values("px").iloc[0]
    h=mr.harmonise(pd.DataFrame([s]),out)
    if len(h):
        e=h.by.iloc[0]/(-h.bx.iloc[0]); se=h.sy.iloc[0]/abs(h.bx.iloc[0]); print(f"   lead {s.rsid} ea={s.ea} bx={s.bx:.3f} p={s.px:.1e}"); show("lead Wald",e,se)
    for r2 in [0.001,0.01]:
        ins,_=mr.select(x,ref,G,r2); h=mr.harmonise(ins,out); r=mr.ivw(-h.bx.values,h.by.values,h.sy.values)
        print(f"   r2<{r2}: n={len(h)} Q={r['Q']:.1f} df={r['df']}"); show(f"IVW r2<{r2}",r['est'],r['se_re'])
    ins,_=mr.select(x,ref,G,0.6); h=mr.harmonise(ins,out)
    R=mr.corr(G,h.row.values,h.ldsign.values)
    e,se,k=pca_ivw(-h.bx.values,h.by.values,h.sy.values,R); print(f"   PCA-IVW (r2<0.6, {len(h)} SNPs, {k} PCs)"); show("PCA-IVW",e,se)
    lam=0.05; Rr=(1-lam)*R+lam*np.eye(len(R)); r=mr.ivw(-h.bx.values,h.by.values,h.sy.values,Rr); show("corr-IVW (5% shrinkage)",r['est'],r['se_re'])
