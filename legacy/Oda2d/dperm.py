import numpy as np

def dperm(KP, K1):
    """
    Calculate permeability as a function of direction based on Brown & Bruhn 1998 (JGR 103(B2), 2489-2500).

    Parameters:
    - KP: 2x2 matrix
    - K1: scalar

    Returns:
    - an: array of angles from 0 to 2*pi
    - r: array of permeabilities corresponding to each angle
    """
    
    # Create an array of angles from 0 to 2*pi with a step of 0.001
    an = np.linspace(0, 2 * np.pi, int(2 * np.pi / 0.001) + 1)
    
    # Compute r using the given formula
    r = (KP[0, 0] * np.cos(an)**2 + 2 * KP[0, 1] * np.cos(an) * np.sin(an) + KP[1, 1] * np.sin(an)**2) / K1
    
    return an, r
