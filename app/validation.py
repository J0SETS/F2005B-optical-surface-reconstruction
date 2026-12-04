"""Pure comparisons of modeled exits with measurements or another trace."""
import numpy as np


def compare_exits(predicted, reference):
    """Return position/direction errors on the common valid mask, never NaN stats."""
    mask = np.asarray(predicted['valid'], bool).copy()
    mask &= np.asarray(reference.get('valid', np.ones_like(mask)), bool)
    mask &= np.isfinite(reference['exit_xy']).all(axis=-1) & np.isfinite(reference['w_out']).all(axis=-1)
    position = np.full(mask.shape, np.nan)
    angle = np.full(mask.shape, np.nan)
    if np.any(mask):
        position[mask] = np.linalg.norm(predicted['exit_xy'][mask]-reference['exit_xy'][mask], axis=-1)
        # Chord-to-angle avoids the precision loss of acos near zero degrees.
        delta = np.linalg.norm(predicted['w_out'][mask]-reference['w_out'][mask], axis=-1)
        angle[mask] = 2000*np.arcsin(np.clip(delta/2, 0, 1))
    return dict(valid_count=int(mask.sum()), total_count=int(mask.size),
                position_rmse_mm=float(np.sqrt(np.mean(position[mask]**2))) if mask.any() else None,
                position_max_mm=float(position[mask].max()) if mask.any() else None,
                direction_rmse_mrad=float(np.sqrt(np.mean(angle[mask]**2))) if mask.any() else None,
                direction_max_mrad=float(angle[mask].max()) if mask.any() else None,
                position_errors_mm=position, direction_errors_mrad=angle, valid=mask)


def scalar_metrics(metrics):
    """Strip maps for a small UI table or JSON export."""
    return {key: value for key, value in metrics.items() if not isinstance(value, np.ndarray)}


def consistency_check(baseline, equal_index_trace, tolerance_mm=1e-8):
    """Require matching masks and all-ray agreement, not just a convenient subset."""
    same_mask = np.array_equal(baseline['valid'], equal_index_trace['valid'])
    metrics = compare_exits(equal_index_trace, baseline)
    error = metrics['position_max_mm']
    passed = same_mask and metrics['valid_count'] > 0 and error is not None and error < tolerance_mm
    return dict(passed=bool(passed), max_error_mm=error, tolerance_mm=tolerance_mm,
                matching_valid_masks=bool(same_mask))
