"""(1) timeline_projections: CSV projections and the figure built from a dump, against the dump itself
    (hand case of O-10: stress -> grout -> interval, one tendon P1 at 1300 MPa, 1000 mm2).
(2) sls_state_plots.export_sls_state_plots through `gensec run` on examples/example_staged_cracking.yaml:
    files written per SLS point; the fibre file of each point must balance to the cumulative demand of that point
    as printed in sls_summary.json."""
import sys, os, warnings, json, csv, io
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs, w01_dump_structure as W, q02_interval as Q
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from gensec.output import timeline_projections as TP
def projections():
    dump = W.build(Q.Y % {"wic": "false"})[0]
    return dump, TP.project_zones_csv(dump), TP.project_tendons_csv(dump), TP.project_steps_csv(dump)
if __name__ == "__main__":
    dump, z, t, s = projections()
    print("zones.csv:\n" + z.strip()[:500]); print("tendons.csv:\n" + t.strip()[:700]); print("steps.csv:\n" + s.strip()[:1500])
    print("dump: tendon", {k: dump["tendons"][0][k] for k in dump["tendons"][0]}, "| steps", [(x["index"], x["kind"], x.get("time_days", x.get("t"))) for x in dump["steps"]])
    fig = TP.project_timeline_figure(dump); fig = fig if hasattr(fig, "axes") else plt.gcf()
    for ax in fig.axes:
        print("figure axis:", ax.get_title()[:60], "| x", ax.get_xlabel(), "| y", ax.get_ylabel(), "| texts:", [tx.get_text()[:40] for tx in ax.texts][:14], "| ticks:", [tk.get_text() for tk in ax.get_xticklabels()][:8])
        for l in ax.lines:
            x = np.asarray(l.get_xdata(), float); y = np.asarray(l.get_ydata(), float)
            if x.size: print("    line", l.get_label()[:20], np.round(x, 3).tolist()[:8], np.round(y, 3).tolist()[:8])
    plt.close("all")
    out, js, names, d = gs.run_cli(open("examples/example_staged_cracking.yaml").read(), extra=("--n-points", "40"))
    sl = [n for n in names if "sls" in n.lower()]; print("SLS files:", sl[:30])
    if "Done." not in out: print(out[-800:])
    for k in js:
        if "sls" in k.lower(): print(k, json.dumps(js[k])[:1600])
