import numpy as np
from scipy.special import gamma

def slipopen(t0, diam, l, stress, C, D, mu, F):
    """
    Joint dilation under shear slip based on equation 10 of Brown
    "Simple mathematical model of rough fracture", JGR, 1995.

    Parameters:
    - t0: fracture aperture before slip
    - diam: fracture length
    - l: direction cosines of fracture normal
    - stress: stress tensor on whole system of fractures
    - C: scaling factor for power spectrum of fracture roughness
    - D: fractal dimension of fracture roughness for SURFACE (2<D<3)
    - mu: coefficient of friction
    - F: fraction of total joint length that a joint slips when shear stress is high enough

    Returns:
    - t: joint aperture after slip (t0 when the joint does not slip)
    - m0: additional variance of aperture heights created by slip,
      or None when the joint does not slip

    Based on Brown & Bruhn 1998 (JGR 103(B2), 2489-2500)
    """

    alpha = 7 - 2 * D

    # transform stress to new axes parallel and perpendicular to the fracture
    aij = np.array([[l[0], l[1]], [-l[1], l[0]]])
    # (a S a^T; the original a S a gave wrong normal and shear stresses)
    stress_transformed = aij @ stress @ aij.T

    # Compute the normal stress
    sn = stress_transformed[0, 0]

    # Compute the shear stress
    ss = abs(stress_transformed[0, 1])

    # Initialize return values
    t = t0
    m0 = None

    # Check for slip conditions (strict: no slip at zero stress)
    if ss > mu * sn:
        slip = F * diam
        # Brown & Bruhn (1998) eq. 13: Gamma((alpha + 1) / 2) squared
        # (the original code had (Gamma(alpha + 1) / 2) squared)
        denom = 2 ** (alpha - 1) * gamma((alpha + 1) / 2) ** 2
        m0 = -C * (np.pi * slip ** (alpha - 1) * (1 / np.cos(alpha * np.pi / 2))) / denom
        t = t0 + 3 * np.sqrt(m0)

    return t, m0
