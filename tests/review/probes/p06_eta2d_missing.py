"""eta_2D availability vs N for eps_su = 0.0675 (0.9*eps_uk of class C
steel) and 0.01, column 400x600 8phi20, fck 30."""
import sys, os, warnings
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
B,H=400.,600.; A1=np.pi/4*20**2
xy=[(50,50),(200,50),(350,50),(50,300),(350,300),(50,550),(200,550),(350,550)]
rb="\n".join(f"    - {{y: {y}, x: {x}, As: {A1!r}, material: s, embedded: true}}" for x,y in xy)
Ns=(-4500,-3000,-2000,-1500,-1000,-750,-500,-250,0,200)
for esu in (0.0675,0.01):
    dem=[(f"D{i}",Nk,100.0,0.0) for i,Nk in enumerate(Ns)]
    y=gs.rect_yaml(B,H,[],fck=30.0,nfy=30,nfx=20,esu=esu,demands=dem).replace("  rebars:\n","  rebars:\n"+rb+"\n")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res,ctx=gs.verify(y,n_points=50,flags={"eta_2D":True})
    print(f"eps_su={esu}: N range [{ctx['nm']['N'].min()/1e3:.0f},{ctx['nm']['N'].max()/1e3:.0f}] kN")
    for i,Nk in enumerate(Ns):
        r=res[f"D{i}"]; print(f"   N={Nk:6d}  eta_2D={r.get('eta_2D')}  eta_norm={r['eta_norm']} inside={r['inside']} verified={r['verified']}")
