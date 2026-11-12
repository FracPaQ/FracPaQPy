import numpy as np

def walsh(t0, l, stress, A, B):
    """
    Estimate the aperture of a fracture as a function of normal stress
    using Walsh's exponential closure law: delta = A + B*ln(sn).

    Relationships of A, and B to joint roughness and elastic properties
    are given by Brown & Scholz, "Closure of Rock Joints", JGR, 1986.

    Parameters:
    - t0: Initial aperture
    - l: Direction cosines of fracture normal
    - stress: Stress tensor
    - A, B: Constants related to joint roughness and elastic properties

    Returns:
    - t: Aperture after applying Walsh's closure law

    Based on Brown & Bruhn 1998 (JGR 103(B2), 2489-2500)
    """

    # Compute the normal stress
    sn = np.dot(l, np.dot(stress, l))

    # Walsh's exponential closure law
    if sn < np.exp(-A/B):
        closure = 0
    else:
        closure = A + B * np.log(sn)

    # Ensure we don't pinch off completely
    if closure > t0:
        closure = t0 - 1.0e-6

    # Aperture
    t = t0 - closure

    return t
