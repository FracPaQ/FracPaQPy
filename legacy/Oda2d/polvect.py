import numpy as np

def polvect(angle):
    """
    Direction Cosine Function for Fracture Pole in 2D.
    x1 is horizontal & '+' to the right, x2 is '+' vertical upwards.
    This function converts the angle of a fracture trace to a direction
    cosine of a fracture pole (90 deg. to trace).
    The output is a 1 row, 2 columns vector named 'p'.
    'angle' is measured counterclockwise from x1 axis.
    It checks to see which quadrant the angle is located in and raises an error
    if angle is greater than 180deg.

    Based on Brown & Bruhn 1998 (JGR 103(B2), 2489-2500)

    Parameters:
    - angle: Angle of the fracture trace

    Returns:
    - p: Direction cosine of the fracture pole
    """
    
    if angle > 180:
        raise ValueError("Angle greater than 180 degrees")

    if angle <= 90:
        # pole is located in northwest quadrant
        # change angle to radians, modify signs for fracture pole
        alpha = np.radians(angle)
        p = [-np.sin(alpha), np.cos(alpha)]
    else:
        # pole is located in southwest quadrant
        # modify pole and change angle to radians
        beta = np.radians(angle - 90)
        p = [-np.cos(beta), -np.sin(beta)]

    return p
