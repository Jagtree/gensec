"""Exterior demands: reported eta vs true exceedance (independent
oracle M_Rd at the demand's N).  Doubly reinforced 300x500, 3phi16+3phi16."""
import sys, os, json, subprocess, tempfile
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
from ref_rc import Conc, Steel, RectRC
B,H=300.,500.; As=3*np.pi/4*16**2
fcd=0.85*25/1.5; fyd=450/1.15
ref = RectRC(B,H,Conc(fcd),[(40,As,Steel(fyd,eps_ud=0.0675)),(460,As,Steel(fyd,eps_ud=0.0675))],embedded=True)
dem=[]; truth={}
for Nk in (-2000,-1500,-1000,-500,0,200):
    Mref,_=ref.m_rd(Nk*1e3,n_scan=4000)
    for f in (1.05,1.2,1.5,2.0):
        nm=f"N{Nk}_f{f}".replace('-','m').replace('.','p'); dem.append((nm,Nk,round(f*Mref/1e6,3),0.0)); truth[nm]=f
y=gs.rect_yaml(B,H,[(40,As,[40,150,260]),(460,As,[40,150,260])],nfy=50,nfx=1,demands=dem)
y+="\nenvelopes:\n  - name: ENV_all_exterior\n    members:\n"+"".join(f"      - {{ref: {d[0]}}}\n" for d in dem)
for npts in (50,200):
    res,ctx=gs.verify(y,n_points=npts)
    eng=ctx["engine"]; data=ctx["data"]
    ddb={d["name"]:d for d in data["demands"]}
    env=eng.check_envelope(data["envelopes"][0], ddb)
    n1=sum(1 for k,r in res.items() if r["eta_norm"]<=1.0); nb=sum(1 for k,r in res.items() if max(r["eta_norm"],r["eta_norm_beta"])<=1.0)
    print(f"\nn_points={npts}: {len(res)} demands, all truly outside by factor 1.05..2.0")
    print("  demand-level verified flags True:", sum(r["verified"] for r in res.values()))
    print("  reported eta_norm range: [%.4f, %.4f]; eta_norm_beta range [%.4f, %.4f]"%(min(r["eta_norm"] for r in res.values()),max(r["eta_norm"] for r in res.values()),min(r["eta_norm_beta"] for r in res.values()),max(r["eta_norm_beta"] for r in res.values())))
    print("  demands whose governing reported eta (max of the two, rounded) <= 1.0:", nb)
    for k in list(res)[:8]: print("   ",k,"true M/M_Rd=",truth[k],"eta_norm=",res[k]["eta_norm"],"eta_norm_beta=",res[k]["eta_norm_beta"],"verified=",res[k]["verified"])
    print("  ENVELOPE of all 24 exterior members: eta_max=",env["eta_max"],"verified=",env["verified"],"governing=",env["governing_member"])
    from gensec.output.summary import compute_statistics
    try:
        st=compute_statistics(list(res.values()),"demand"); print("  summary stats:",{k:st[k] for k in ("n_total","n_verified","n_fail","eta_max","all_verified")})
    except Exception as e: print("  stats call failed:",repr(e)[:200])
