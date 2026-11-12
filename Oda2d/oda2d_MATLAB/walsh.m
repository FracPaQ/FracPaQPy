%%%
% function t = walsh(t0, l, stress, A, B)
%%%

function t  = walsh(t0, l, stress, A, B)

    % Estimate the aperture of a fracture as a function of normal stress
    % using Walsh's exponential closure law: delta = A + B*ln(sn)

    % Relationships of A, and B to joint roughness and elastic properties
    % are given by Brown & Scholz, "Closure of Rock Joints", JGR, 1986

    % A depends on E, nu, radius of curvature of asperities, ...
    % B is essentially the st.dev. of the aperture: actually, B is
    % the st.dev. of the best fitting exponential distribution of the upper
    % part of the aperture distribution

    % Based on Brown & Bruhn, 1996

    % Compute the normal stress
    sn = l * (stress *l');

    % Walsh's exponential closure law
    if sn < exp(-A/B)
        closure = 0;
    else
        closure = A + B*log(sn);
    end

    if closure > t0     % make sure we don't pinch off completely
        closure = t0 - 1.0e-6;
    end

    % Aperture
    t = t0 - closure;