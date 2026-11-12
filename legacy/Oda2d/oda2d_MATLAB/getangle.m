%%%
% function phi = getangle(n1,n2)
%%%

function phi = getangle(n1,n2)

    % Converts direction cosines in the x-y plane into angle degrees
    % measured counterclockwise for '+' x-axis

    % Based on Brown & Bruhn 1996

    % Step 1: convert from lower to upper quadrants if needed.
    if (n2 < 0)
        n1 = -n1;
        n2 = -n2;
    end

    % Step 2: compute the angle in degrees depending on NE or NW quadrant
    if (n1 >= 0 & n2 >= 0)
        phi = acos(n1)*180*pi;
        % NE quadrant
    end
    if (n1 < 0 & n2 >= 0)
        phi = acos(n2)*180/pi + 90;
        % NW quadrant
    end