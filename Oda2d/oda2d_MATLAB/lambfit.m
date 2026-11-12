%%% 
% function [lm] = lambfit(Fo)
%%%

function [lm] = lambfit(Fo)

    % Estimate value of lambda for 2D permeability calculation.
    % Note: coefficients of the equation were determined from graphs in 
    % paper by Oda and Hatsuyama (1987, J. Geophys. Res.).
    % The Max value for lambda is 1/12 or 0.08333

    % Based on Brown & Bruhn 1996

    lm = 0.0210 + 0.0017*Fo;
    
    if lm > 0.0833
        lm = 0.0833;
    end