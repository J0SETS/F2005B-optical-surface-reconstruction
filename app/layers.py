"""Pure matched-ray interpolation of reconstructed outer interfaces (mm)."""
import numpy as np

from reconstruction_to_stl import validate_surface_grids
from app.geometry import validate_ordered_surfaces


def build_layers(p1, p2, middle_fraction=1/3):
    """Return four interfaces, fractions and geometric width statistics.

    S(lambda) = p1 + lambda*(p2-p1), lambda=(0,(1-m)/2,(1+m)/2,1).
    The outer arrays are exact copies. Width means pointwise Euclidean distance
    along the matched-ray connector, not normal thickness or traced optical length.
    Constant normal thickness alone does NOT imply these matched-ray connectors
    are normal: this blend equals parallel normal offsets only for normal
    correspondence. A planar slab remains parallel under the blend.
    """
    m = float(middle_fraction)
    if not np.isfinite(m) or not .02 <= m <= .98:
        raise ValueError('middle_fraction must be between 0.02 and 0.98.')
    front, back = validate_ordered_surfaces(p1, p2)
    fractions = np.array([(1-m)/2, m, (1-m)/2])
    lambdas = np.r_[0., np.cumsum(fractions)]
    interfaces = [front, front+lambdas[1]*(back-front),
                  front+lambdas[2]*(back-front), back]
    for surface in interfaces[1:-1]:
        # Check each interior's XY cells with the existing validator. Its global
        # Z-range separation rule applies to the inverse outer pair, not to thin
        # interior layers on curved glass, whose Z ranges can legitimately overlap.
        shifted = surface+np.array([0., 0., np.ptp(surface[..., 2])+1.])
        validate_surface_grids(surface, shifted)
    total_width = np.linalg.norm(back-front, axis=-1)
    widths = fractions[:, None, None]*total_width
    stats = [dict(layer=i+1, fraction=float(f), percent=float(100*f),
                  mean_mm=float(w.mean()), min_mm=float(w.min()), max_mm=float(w.max()))
             for i, (f, w) in enumerate(zip(fractions, widths))]
    return dict(interfaces=interfaces, lambdas=lambdas, fractions=fractions,
                widths_mm=widths, total_width_mm=total_width, statistics=stats)
