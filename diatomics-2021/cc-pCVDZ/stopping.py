"""Provisional direct versus zero-PT2 property check."""
from fit import fit

limits = dict(re_pm=.001, omega_e_cm1=.1, omega_exe_cm1=.1, D0_kcal_mol=.01)


def prediction(a, b):
    # Fit Evar + PT2 against signed PT2. The intercept equals that of Evar.
    x, y = a["pt2_Eh"], b["pt2_Eh"]
    if abs(y) < 1e-14:
        return b["total_energy_Eh"]
    if abs(x - y) < 1e-14 or abs(y) >= abs(x):
        raise ValueError("PT2 failed to decrease or is numerically degenerate")
    return b["total_energy_Eh"] - y * (a["total_energy_Eh"] - b["total_energy_Eh"]) / (x - y)


def half_tolerance(previous, current, properties, masses):
    old_points, old_fragments = previous
    points, fragments = current
    if len(points) != 19 or len(old_points) != 19 or len(old_fragments) != len(fragments):
        raise ValueError("Incomplete grid or fragment set")
    for a, b in zip(old_points + old_fragments, points + fragments):
        if (a["species"], a["r_angstrom"]) != (b["species"], b["r_angstrom"]):
            raise ValueError("Mismatched points")
    try:
        curve = [dict(r_angstrom=b["r_angstrom"], total_energy_Eh=prediction(a, b))
                 for a, b in zip(old_points, points)]
        dissociation = sum(prediction(a, b) for a, b in zip(old_fragments, fragments))
        estimate = fit(curve, dissociation, masses)
    except (ValueError, AssertionError, ArithmeticError) as error:
        return dict(passed=False, reason=str(error) or "Invalid extrapolated fit")
    gap = {k: abs(properties[k] - estimate[k]) for k in limits}
    return dict(extrapolated=estimate, gap=gap,
                passed=all(gap[k] <= limit / 2 for k, limit in limits.items()))
