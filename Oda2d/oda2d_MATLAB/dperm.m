
%%%
% function [an, r] = dperm(KP, K1)
%%%

function [an, r] = dperm(KP, K1)

    % Calculate permeability as a function of direction
    % Based on Brown & Bruhn 1996

    an = linspace(0:0.001:(2*pi));
    r = (KP(1,1) .* (cos(an).^2) + 2*KP(1,2).*cos(an).*sin(an) + (KP(2,2) .* sin(an).^2))/K1;