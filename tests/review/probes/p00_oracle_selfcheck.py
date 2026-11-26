"""Self-check of the review oracle against closed forms (no gensec)."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
from ref_rc import Conc, Steel, RectRC
# Singly reinforced, EN 1992 parabola-rectangle, fck<=50:
# block coefficients beta1 = 1-eps_c2/(3 eps_cu2) = 17/21,
# beta2 = 99/238 (centroid depth / x)  [closed form of (3.17)].
b,h,d,As = 300.,500.,460.,4*314.159265
fcd, fyd = 0.85*25/1.5, 450/1.15
x = As*fyd/(17/21*b*fcd)
M_cf = As*fyd*(d-99/238*x)
sec = RectRC(b,h,Conc(fcd),[(h-d,As,Steel(fyd,eps_ud=0.0675))],embedded=False)
M,pl = sec.m_rd(0.0)
print(f"closed form M={M_cf/1e6:.4f} kNm  oracle M={M/1e6:.4f} kNm  ratio={M/M_cf:.6f}  plane={pl}")
print("x/d=",x/d,"eps_s at ult=",0.0035*(d-x)/x)
