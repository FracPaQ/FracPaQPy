def lambfit(Fo):
    """
    Estimate value of lambda for 2D permeability calculation.
    Note: coefficients of the equation were determined from graphs in 
    the paper by Oda and Hatsuyama (1987, J. Geophys. Res.).
    The Max value for lambda is 1/12 or 0.08333.

    Based on Brown & Bruhn 1998 (JGR 103(B2), 2489-2500).

    Parameters:
    - Fo: Input parameter

    Returns:
    - lm: Estimated lambda value
    """
    
    # Brown & Bruhn (1998) eq. 8 (least-squares fit to Oda et al. 1987,
    # Fig. 12). The original MATLAB code used 0.0210 + 0.0017 * Fo.
    lm = 0.0162 + 0.0021 * Fo
    
    # Ensure that the maximum value for lambda is 0.0833
    if lm > 1.0 / 12.0:
        lm = 1.0 / 12.0

    return lm
