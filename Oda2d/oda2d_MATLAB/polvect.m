%%%
% function [p] = polvect(angle)
%

function [p] = polvect(angle)

    % Direction Cosine Function for Fracture Pole in 2D:
    % x1 is horizontal & '+' to the right, x2 is '+' vertical upwards.
    % This function converts the angle of a fracture trace to a direction
    % cosine of a fracture pole (90 deg. to trace).
    % The output is a 1 row, 2 columns vector named 'p'.
    % 'angle' is measure counterclockwise from x1 axis.
    % check to see which quadrant the angle is located in and write an error
    % message if angle is greater that 180deg.

    % Based on Brown and Bruhn, 1996

    if (angle > 180)
        problem = 'angle greater than 180 degrees'
        return
    end

    if (angle <= 90)
        % pole is located in northwest quadrant
        % change angle to radians, modify signs for fracture pole
        alpha = angle*pi/180;
        p(1) = -sin(alpha);
        p(2) = cos(alpha);

    else
        % pole is located in southwest quadrant
        % modify pole and change angle to radians
        beta = (angle - 90)*pi/180;
        p(1) = -cos(beta);
        p(2) = -sin(beta);
    end