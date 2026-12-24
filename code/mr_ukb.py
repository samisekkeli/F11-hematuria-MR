import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)  # so sibling modules import under python3 -I
D = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else "data"
O = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else "out"
os.makedirs(O, exist_ok=True)
sys.argv = [sys.argv[0], D]  # mr.py reads its data directory from argv[1]
import mr, numpy as np, pandas as pd, json
from scipy import stats
u=pd.read_csv(f"{D}/ukb593_regions.tsv",sep="\t"); u.columns=[c.strip("#") for c in u.columns]
u=u[(u.REF.str.len()==1)&(u.ALT.str.len()==1)]
u=u.rename(columns={"ID":"rsid","ALT":"ea_y","REF":"oa_y","beta":"by","sebeta":"sy","pval":"py","af":"eaf_y"})[["rsid","ea_y","oa_y","by","sy","py","eaf_y"]]
def harm(ins):
    m=ins.merge(u,on="rsid"); same=(m.ea==m.ea_y)&(m.oa==m.oa_y); flip=(m.ea==m.oa_y)&(m.oa==m.ea_y)
    m=m[same|flip].copy(); m.loc[flip[same|flip].values,"by"]*=-1; return m
def ci(e,s,z): return f"OR={np.exp(e):.3f} ({np.exp(e-z*s):.3f}-{np.exp(e+z*s):.3f}) p={2*stats.norm.sf(abs(e/s)):.3g}"
res={}
for g in ["F11","F2","F10"]:
    x=mr.load_pqtl(g); ref,G=mr.load_ld(g); mvp=mr.load_mvp(g)
    print("==",g)
    for lbl,r2 in [("r2<0.1",0.1),("r2<0.001",0.001),("lead",None)]:
        if r2 is None:
            ins=x[(x.eaf>0.01)&(x.eaf<0.99)].sort_values("px").iloc[[0]]
        else:
            ins,_=mr.select(x,ref,G,r2)
        hu=harm(ins); hm=mr.harmonise(ins,mvp)
        ru=mr.ivw(-hu.bx.values,hu.by.values,hu.sy.values); rm=mr.ivw(-hm.bx.values,hm.by.values,hm.sy.values)
        # fixed-effect combination across outcome datasets
        w=np.array([1/rm['se_re']**2,1/ru['se_re']**2]); e=np.array([rm['est'],ru['est']])
        ec=(w*e).sum()/w.sum(); sc=1/np.sqrt(w.sum()); Q=(w*(e-ec)**2).sum(); I2=max(0,(Q-1)/Q)*100 if Q>0 else 0
        print(f"  {lbl}: MVP n={len(hm)} {ci(rm['est'],rm['se_re'],mr.Z983)} | UKB n={len(hu)} {ci(ru['est'],ru['se_re'],mr.Z983)} | combined {ci(ec,sc,mr.Z983)} I2={I2:.0f}%")
        res[f"{g}_{lbl}"]=dict(mvp=[rm['est'],rm['se_re'],len(hm)],ukb=[ru['est'],ru['se_re'],len(hu)],comb=[ec,sc,I2])
json.dump(res,open(f"{O}/gate_ukb_combined.json","w"),indent=1,default=float)
