"""Far-tail curvature for the fixed degree-1010 upper witness at -23."""

from flint import ctx

from selected_full import field_modes
from selected_projection_math import reflected
from selected_quartic import limits, require


def curvature_upper(head, shape):
    """Bound the curvature from the witness cells and the 80 physical head waves."""
    require(len(head) == 80 and all(0 < g < 10000 and a > 0 for g, a in head),
            "strong upper curvature head")
    require(shape["height"] == 10000 and shape["degree"] == 1010
            and len(shape["sets"]) == 1012, "strong upper curvature cells")
    with ctx.workprec(240):
        cap_modes = field_modes(shape["sets"])[3]
        return limits(reflected(cap_modes, head, 10000), 25)[1]
