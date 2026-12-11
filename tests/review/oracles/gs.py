"""Thin helpers to drive GenSec through its public YAML loader."""
import os, tempfile, textwrap
import numpy as np
from scipy.spatial import ConvexHull


def load(yaml_text):
    from gensec.io_yaml import load_yaml
    fd, path = tempfile.mkstemp(suffix=".yaml")
    with os.fdopen(fd, "w") as f:
        f.write(textwrap.dedent(yaml_text))
    try:
        return load_yaml(path)
    finally:
        os.unlink(path)


def hull_m_at_n(N, M, N0):
    """(M_min, M_max) of the convex hull of the cloud at axial N0."""
    pts = np.column_stack([N, M])
    h = ConvexHull(pts)
    v = pts[h.vertices]
    lo, hi = np.inf, -np.inf
    n = len(v)
    for i in range(n):
        a, b = v[i], v[(i + 1) % n]
        if (a[0] - N0) * (b[0] - N0) <= 0 and a[0] != b[0]:
            t = (N0 - a[0]) / (b[0] - a[0])
            m = a[1] + t * (b[1] - a[1])
            lo, hi = min(lo, m), max(hi, m)
    return lo, hi


RECT_YAML = """
code: {code}
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  c:
    type: concrete_ec2_gen1_custom
    fck: {fck}
    gamma_c: {gc}
    long_term_reduction_factor: {acc}
    n_parabola: {n}
    eps_c2: {ec2}
    eps_cu2: {ecu}
    fctm: 0.0
    Ec: 0.0
  s:
    type: steel
    fyk: {fyk}
    gamma_s: {gs}
    Es: {Es}
    k_hardening: {k}
    eps_su: {esu}
    eps_uk: {euk}
    works_in_compression: true
section:
  B: {B}
  H: {H}
  bulk_material: c
  n_fibers_y: {nfy}
  n_fibers_x: {nfx}
  rebars:
{rebars}
demands:
{demands}
"""


def rect_yaml(B, H, layers, *, code="ec2", fck=25.0, gc=1.5, acc=0.85, n=2.0,
              ec2=-0.002, ecu=-0.0035, fyk=450.0, gs=1.15, Es=200000.0,
              k=1.0, esu=0.0675, nfy=100, nfx=1, demands=None, embedded=None,
              euk=None):
    """layers: list of (y, As_total, [x positions]) -> one rebar per x."""
    rb = []
    for (y, As, xs) in layers:
        for x in xs:
            # Phase 44 A-6 (input adaptation): 'embedded' is required; the
            # value that was implicit for embedded=None (true) is written.
            e = f", embedded: {str(True if embedded is None else embedded).lower()}"
            rb.append(f"    - {{y: {y}, x: {x}, As: {As/len(xs)!r}, material: s{e}}}")
    dm = demands or [("D0", 0.0, 0.0, 0.0)]
    ds = "\n".join(f"  - {{name: {nm}, N_kN: {N}, Mx_kNm: {Mx}, My_kNm: {My}}}"
                   for nm, N, Mx, My in dm)
    return RECT_YAML.format(code=code, fck=fck, gc=gc, acc=acc, n=n, ec2=ec2,
                            ecu=ecu, fyk=fyk, gs=gs, Es=Es, k=k, esu=esu,
                            # Phase 44 L-2 (input adaptation): eps_uk is
                            # required; None writes eps_su, the law of
                            # Phases 39-43.
                            euk=esu if euk is None else euk,
                            B=B, H=H, nfy=nfy, nfx=nfx, rebars="\n".join(rb),
                            demands=ds)


def verify(yaml_text, n_points=50, flags=None):
    """Demand verdicts exactly as `gensec run` computes them
    (same call sequence as gensec.cli._run for plain demands)."""
    from gensec.solver import FiberSolver, NMDiagram, VerificationEngine
    data = load(yaml_text)
    section = data["section"]
    solver = FiberSolver(section)
    is_biaxial = section.n_fibers_x > 1 and section.n_fibers_y > 1
    nm_gen = NMDiagram(solver)
    nm_data = nm_gen.generate(n_points=n_points)
    nm_3d = None
    if is_biaxial:
        nm_3d = nm_gen.generate_biaxial(n_angles=36,
                                        n_points_per_angle=n_points)
    dom = nm_3d if nm_3d is not None else nm_data
    opts = dict(data.get("output_options", {}))
    opts.update(flags or {})
    eng = VerificationEngine(dom, nm_gen, opts, n_points=n_points)
    res = eng.check_demands(data["demands"])
    return {r["name"]: r for r in res}, dict(data=data, nm_gen=nm_gen,
                                              nm=nm_data, nm_3d=nm_3d,
                                              engine=eng)


def run_cli(yaml_text, extra=()):
    """Run `gensec run` on a YAML text; return (stdout, {file name: parsed JSON}, output dir listing)."""
    import json, subprocess, sys, shutil
    d = tempfile.mkdtemp(prefix="gsrun_")
    path = os.path.join(d, "in.yaml")
    with open(path, "w") as f:
        f.write(textwrap.dedent(yaml_text))
    out = os.path.join(d, "out")
    env = dict(os.environ, PYTHONPATH="src", MPLBACKEND="Agg")
    p = subprocess.run([sys.executable, "-m", "gensec", "run", path, "--output-dir", out, *extra],
                       env=env, capture_output=True, text=True)
    js, names = {}, []
    if os.path.isdir(out):
        for root, _, files in os.walk(out):
            for fn in files:
                rel = os.path.relpath(os.path.join(root, fn), out); names.append(rel)
                if fn.endswith(".json"):
                    try: js[rel] = json.load(open(os.path.join(root, fn)))
                    except Exception as e: js[rel] = f"unreadable: {e}"
    return p.stdout + ("\n[stderr] " + p.stderr[-1500:] if p.returncode else ""), js, sorted(names), d
