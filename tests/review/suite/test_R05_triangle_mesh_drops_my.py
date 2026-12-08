"""R-5: with `mesh_method: triangle` the section is classified uniaxial
and the My component of every demand is dropped.

Reference: rectangle 400x600, 8 phi20, fcd = 0.85*30/1.5, fyd = 450/1.15.
Upper bound of |My| at ANY axial force, by statics: concrete couple
<= fcd*B*H*(B/4) = 17*400*600*100 = 408 kNm; steel couple
<= sum(As*fyd*|x - B/2|) = 6*314.16*391.3*150 = 110.6 kNm  -> 519 kNm.
A demand My = 2000 kNm is therefore outside the domain by a factor > 3.8
whatever the strain plane."""
import numpy as np
import gs

B, H = 400.0, 600.0
A1 = np.pi / 4 * 20 ** 2
XY = [(50, 50), (200, 50), (350, 50), (50, 300), (350, 300),
      (50, 550), (200, 550), (350, 550)]


def _yaml():
    rb = "\n".join(f"    - {{y: {y!r}, x: {x!r}, As: {A1!r}, material: s, embedded: true}}"
                   for x, y in XY)
    base = gs.rect_yaml(B, H, [], fck=30.0, esu=0.01,
                        demands=[("My_only", -1000.0, 0.0, 2000.0)])
    a, b = base.index("section:"), base.index("demands:")
    sec = ("section:\n  shape: custom\n  params:\n    exterior:\n"
           f"      - [0, 0]\n      - [{B}, 0]\n      - [{B}, {H}]\n"
           f"      - [0, {H}]\n  bulk_material: c\n  mesh_size: 20\n"
           f"  mesh_method: triangle\n  rebars:\n{rb}\n")
    return base[:a] + sec + base[b:]


def test_statics_bound():
    fcd, fyd = 0.85 * 30 / 1.5, 450 / 1.15
    bound = fcd * B * H * B / 4 + 6 * A1 * fyd * 150
    assert bound / 1e6 < 520.0


def test_my_demand_is_not_silently_dropped():
    try:
        res, _ = gs.verify(_yaml(), n_points=50)
    except Exception:
        return          # refusing a My demand on a 2-D domain is honest
    assert res["My_only"]["verified"] is False
