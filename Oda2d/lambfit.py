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
    
    # NB: Brown & Bruhn (1998) eq. 8 gives lambda = 0.0162 + 0.0021 F0;
    # the coefficients below are those of the original MATLAB code.
    lm = 0.0210 + 0.0017 * Fo
    
    # Ensure that the maximum value for lambda is 0.0833
    if lm > 0.0833:
        lm = 0.0833

    return lm
