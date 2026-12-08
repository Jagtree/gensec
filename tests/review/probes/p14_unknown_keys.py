"""Misspelt / missing keys: which are refused, which are silently accepted."""
import sys, os, warnings, copy, yaml, tempfile
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import gs
from gensec.io_yaml import load_yaml
warnings.simplefilter("ignore")
base=yaml.safe_load(open("examples/yaml_reference_example.yaml"))
def run(mut,label,show=None):
    d=copy.deepcopy(base)
    try: mut(d)
    except Exception as e: print(f"  [setup-skip] {label}: {e!r}"); return
    fd,p=tempfile.mkstemp(suffix=".yaml"); os.close(fd); yaml.safe_dump(d,open(p,"w"))
    try:
        out=load_yaml(p); extra=""
        if show: 
            try: extra=" -> "+str(show(out))
            except Exception as e: extra=" -> (show failed %r)"%e
        print(f"  ACCEPTED  {label}{extra}")
    except Exception as e:
        print(f"  refused   {label}: {str(e).splitlines()[0][:110]}")
    finally: os.unlink(p)
print("top-level keys:",list(base)); print("demand[0]:",base["demands"][0]); 
print("combination[0]:",str(base.get("combinations",[None])[0])[:300]); print("envelope[0]:",str(base.get("envelopes",[None])[0])[:300]); print("output:",base.get("output"))
def ren(dct,old,new): dct[new]=dct.pop(old)
dem0=lambda o:{k:o["demands"][0][k] for k in ("N","Mx","My")}
run(lambda d:ren(d["demands"][0],"My_kNm","My_knm"),"demand: My_kNm -> My_knm",dem0)
run(lambda d:d["demands"][0].pop("My_kNm"),"demand: My_kNm missing",dem0)
run(lambda d:d["demands"][0].pop("N_kN"),"demand: N_kN missing",dem0)
run(lambda d:d["demands"][0].pop("Mx_kNm"),"demand: Mx_kNm missing",dem0)
run(lambda d:d["demands"][0].update(N_kN="-1500"),"demand: N_kN given as string '-1500'",dem0)
run(lambda d:d["demands"][0].update(N_kN=float("nan")),"demand: N_kN = nan",dem0)
run(lambda d:d["demands"][0].update(N=5.0),"demand: extra key N",dem0)
run(lambda d:d.update(demand=d.pop("demands")),"top: demands -> demand")
run(lambda d:d.update(outputs=d.pop("output")),"top: output -> outputs")
run(lambda d:d["output"].update(eta_2d=True),"output: eta_2d (lower-case d)")
run(lambda d:d["output"].update(eta_norm="false"),"output: eta_norm: 'false' (string)",lambda o:repr(o["output_options"].get("eta_norm")))
run(lambda d:d["output"].update(delta_N_tol=5),"output: delta_N_tol = 5 (500 %)",lambda o:o["output_options"].get("delta_N_tol"))
run(lambda d:d["section"]["rebars"][0].update(embeded=False),"rebar: embeded (typo)")
run(lambda d:d["section"]["rebars"][0].pop("x"),"rebar: x missing")
run(lambda d:d["section"]["rebars"][0].update(As=-100.0),"rebar: As negative",lambda o:o["section"].rebars[0].As)
run(lambda d:d["section"].update(mesh_sise=5),"section: mesh_sise (typo)")
run(lambda d:d["section"].update(bulk_prestrain=0.001),"section: bulk_prestrain scalar")
if base.get("envelopes"):
    m=lambda d:d["envelopes"][0]["members"]
    run(lambda d:m(d).append({"N_kn":-9000,"Mx_kNm":10, "My_kNm": 0.0}),"envelope member: N_kn typo (inline)",lambda o:o["envelopes"][0]["members"][-1])
    run(lambda d:m(d).append({"Mx_kNm":10, "My_kNm": 0.0}),"envelope member: N_kN missing (inline)",lambda o:o["envelopes"][0]["members"][-1])
    run(lambda d:m(d)[0].update(factr=2.0),"envelope member: factr typo")
if base.get("combinations"):
    c=lambda d:d["combinations"][0]
    run(lambda d:c(d).update(typ="staged"),"combination: typ typo")
    comp=lambda d:(c(d).get("components") or c(d)["stages"][0]["components"])[0]
    run(lambda d:comp(d).update(facto=3.0),"combination component: facto typo")
    run(lambda d:comp(d).pop("factor",None),"combination component: factor missing",lambda o:str(o["combinations"][0])[:200])
run(lambda d:d.pop("code"),"top: code missing")
run(lambda d:d.update(code="EC2"),"top: code: EC2 (upper case)")
