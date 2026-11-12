%%%
% function [t, m0] = slipopen(t0, diam, l, stress, C, D, mu, F)
%%%

function [t, m0] = slipopen(t0, diam, l, stress, C, D, mu, F)
    % Joint dilation under shear slip -- based on equation 10 of Brown
    % "Simple mathematical model of rough fracture", JGR, 1995.

    % t0 = fracture aperture before slip
    % diam = fracture length
    % l = direction cosines of fracture normal
    % stress =  stress tensor on whole system of fractures
    % C = scaling factor for power spectrum of fracture roughness
    % D = fractal dimension of fracture roughness for SURFACE (2<D<3)
    % mu = coefficient of friction
    % F = fractio of total joint length that a joint slips when shear stress is high enough
    % m0 = additional variance of aperture heights crated by slip

    % The joint dilation is 3*sqrt(m0) = three times the standard deviation
    % of the NEW aperture = average NEW aperture -- NEW meaning
    % additional aperture created by slip

    % Based on Brown & Bruhn, 1996

    alpha = 7-2*D;

    % transforma stress to new axes parallel and perpendicular to the fracture
    aij = [l(1) l(2; -l(2) l(1)];
    stress = (aij*stress)*aij;

    % Compute the normal stress
    sn = stress(1,1);

    % Compute the shear stress
    ss = abs(stress(1,2));

    % Check for slip conditions

if ss >= mu*sn
    slip = F*diam;
    denom = 2^(alpha-1) * (gamma(alpha+1)/2)^2; % where 'gamma' is the standard gamma function
    m0 = -C*(pi*slip^(alpha-1)*(1/cos(alpha*pi/2))) / denom;
    t = t0 + 3*sqrt(m0);
end