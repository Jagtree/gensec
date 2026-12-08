"""EN 1992-1-1 Annex B (creep B.1, drying shrinkage B.2), 3.1.4(6)
autogenous shrinkage and 3.3.2(7) relaxation: reviewer's own typing of
the expressions vs gensec.materials.rheology.EC2RheologicalModel."""
import numpy as np, itertools, warnings
from gensec.materials.rheology import EC2RheologicalModel
warnings.simplefilter("ignore")
def phi_ref(fck,cem,RH,h0,t,t0):
    fcm=fck+8
    a1,a2,a3=(35/fcm)**0.7,(35/fcm)**0.2,(35/fcm)**0.5
    if fcm<=35: pRH=1+(1-RH/100)/(0.1*h0**(1/3))                       # (B.3a)
    else:       pRH=(1+(1-RH/100)/(0.1*h0**(1/3))*a1)*a2                # (B.3b)
    bf=16.8/np.sqrt(fcm)                                                 # (B.4)
    al={"S":-1,"N":0,"R":1}[cem]
    t0a=max(t0*(9/(2+t0**1.2)+1)**al,0.5)                               # (B.9)
    bt0=1/(0.1+t0a**0.2)                                                 # (B.5)
    if fcm<=35: bH=min(1.5*(1+(0.012*RH)**18)*h0+250,1500)              # (B.8a)
    else:       bH=min(1.5*(1+(0.012*RH)**18)*h0+250*a3,1500*a3)        # (B.8b)
    bc=((t-t0)/(bH+t-t0))**0.3                                           # (B.7)
    return pRH*bf*bt0*bc
def ecd_ref(fck,cem,RH,h0,t,ts):
    fcm=fck+8
    ad1={"S":3,"N":4,"R":6}[cem]; ad2={"S":0.13,"N":0.12,"R":0.11}[cem]
    bRH=1.55*(1-(RH/100)**3)                                             # (B.12)
    ecd0=0.85*((220+110*ad1)*np.exp(-ad2*fcm/10))*1e-6*bRH               # (B.11)
    kh=np.interp(h0,[100,200,300,500],[1.0,0.85,0.75,0.70])              # Table 3.3
    bds=(t-ts)/((t-ts)+0.04*np.sqrt(h0**3))                              # (3.10)
    return bds*kh*ecd0
def eca_ref(fck,t): return (1-np.exp(-0.2*np.sqrt(t)))*2.5*(fck-10)*1e-6   # (3.11)-(3.13)
def relax_ref(cls,rho,mu,t_h):                                           # (3.28)-(3.30), ratio d_sigma/sigma_pi
    if cls==1: return 5.39*rho*np.exp(6.7*mu)*(t_h/1000)**(0.75*(1-mu))*1e-5
    if cls==2: return 0.66*rho*np.exp(9.1*mu)*(t_h/1000)**(0.75*(1-mu))*1e-5
    return 1.98*rho*np.exp(8.0*mu)*(t_h/1000)**(0.75*(1-mu))*1e-5
worst={"phi":0,"ecd":0,"eca":0}
for fck,cem,RH,(Ac,u),t0,t in itertools.product((25,45,70),("S","N","R"),(50,80),((240000,2000),(60000,1600)),(3,28,90),(365,36500)):
    m=EC2RheologicalModel(fck,cement_class=cem,RH=RH,A_c=Ac,u=u, relaxation_class=2); h0=2*Ac/u
    assert abs(m.h0-h0)<1e-9
    for nm,got,ref in (("phi",m.phi_ec2(t,t0),phi_ref(fck,cem,RH,h0,t,t0)),("ecd",abs(m.eps_cd(t,t0)),ecd_ref(fck,cem,RH,h0,t,t0)),("eca",abs(m.eps_ca(t)),eca_ref(fck,t))):
        r=abs(got/ref-1)
        if r>worst[nm]: worst[nm]=r; wcase=(nm,fck,cem,RH,h0,t0,t,got,ref)
        if r>0.005: print("MISMATCH",nm,dict(fck=fck,cem=cem,RH=RH,h0=h0,t0=t0,t=t),"gensec=%.5g ref=%.5g ratio=%.4f"%(got,ref,got/ref))
print("max relative deviation:",worst)
m=EC2RheologicalModel(45,cement_class="N",RH=70,A_c=240000,u=2000, relaxation_class=2)
for cls,rho in ((1,8.0),(2,2.5),(3,4.0)):
    ms=m.with_steel(1860.0,relaxation_class=cls)
    for mu in (0.6,0.7,0.8):
        for td in (1000/24.,500000/24.):
            try:
                got=ms.relaxation(td,mu); ref=relax_ref(cls,rho,mu,td*24)
                print(f"relaxation class {cls} mu={mu} t={td*24:.0f} h: gensec={got:.5f} ref ratio={ref:.5f}  got/ref={got/ref if ref else float('nan'):.4f}")
            except Exception as e: print("relaxation call failed:",repr(e)[:150]); break
