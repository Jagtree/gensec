"""Reviewer's admissibility predicate (EN 1992-1-1 6.1, Fig. 6.1).

Written from the clause, reads only declared inputs off the section:
polygon vertices, bar/tendon coordinates and the limits declared on
the materials (eps_cu2, eps_c2, eps_su, eps_ud, eps_pe).  Single bulk
material, no construction history."""
import numpy as np


def plane_violations(section, x_ref, y_ref, eps0, chi_x, chi_y, tol=1e-7,
                     pivot_c=True):
    """List of (what, strain, limit) for a plane
    eps = eps0 + chi_x (y - y_ref) - chi_y (x - x_ref)."""
    out = []
    poly = section.polygon
    rings = [poly.exterior] + list(poly.interiors)
    xy = np.vstack([np.asarray(r.coords) for r in rings])
    e = eps0 + chi_x * (xy[:, 1] - y_ref) - chi_y * (xy[:, 0] - x_ref)
    c = section.bulk_material
    ecu, ec2 = float(c.eps_cu2), float(c.eps_c2)
    if e.min() < ecu - tol:
        out.append(("concrete crushing", float(e.min()), ecu))
    if pivot_c:
        at_c = e.min() + (1 - ec2 / ecu) * (e.max() - e.min())
        if at_c < ec2 - tol:
            out.append(("pivot C", float(at_c), ec2))
    for r in section.rebars:
        er = eps0 + chi_x * (r.y - y_ref) - chi_y * (r.x - x_ref)
        lim = float(r.material.eps_su)
        if er > lim + tol:
            out.append((f"rebar {getattr(r, 'name', '?')} tension", float(er), lim))
        if getattr(r.material, "works_in_compression", True) and er < -lim - tol:
            out.append((f"rebar {getattr(r, 'name', '?')} compression", float(er), -lim))
    for t in getattr(section, "tendons", []) or []:
        et = eps0 + chi_x * (t.y - y_ref) - chi_y * (t.x - x_ref) + float(t.eps_pe)
        lim = float(t.material.eps_ud)
        if et > lim + tol:
            out.append((f"tendon {t.name} total strain", float(et), lim))
        if getattr(t.material, "works_in_compression", False) and et < -lim - tol:
            out.append((f"tendon {t.name} compression", float(et), -lim))
    return out
