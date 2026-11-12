import numpy as np

def getangle(n1, n2):
    """
    Converts direction cosines in the x-y plane into angle degrees
    measured counterclockwise from the '+' x-axis.

    Based on Brown & Bruhn 1998 (JGR 103(B2), 2489-2500).

    Parameters:
    - n1, n2: direction cosines

    Returns:
    - phi: angle in degrees
    """
    
    # Step 1: convert from lower to upper quadrants if needed
    if n2 < 0:
        n1 = -n1
        n2 = -n2

    # Step 2: compute the angle in degrees depending on NE or NW quadrant
    if n1 >= 0 and n2 >= 0:
        phi = np.arccos(n1) * (180 / np.pi)  # NE quadrant
    elif n1 < 0 and n2 >= 0:
        phi = np.arccos(n2) * (180 / np.pi) + 90  # NW quadrant

    return phi
