def lambfit(Fo):
    """
    Estimate value of lambda for 2D permeability calculation.
    Note: coefficients of the equation were determined from graphs in 
    the paper by Oda and Hatsuyama (1987, J. Geophys. Res.).
    The Max value for lambda is 1/12 or 0.08333.

    Based on Brown & Bruhn 1996.

    Parameters:
    - Fo: Input parameter

    Returns:
    - lm: Estimated lambda value
    """
    
    lm = 0.0210 + 0.0017 * Fo
    
    # Ensure that the maximum value for lambda is 0.0833
    if lm > 0.0833:
        lm = 0.0833

    return lm
