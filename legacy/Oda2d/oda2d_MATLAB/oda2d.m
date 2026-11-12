function [Fdata, Kdata] = oda2d

    % 2D Fabric and Permeability Tensor for fractured rocks.
    % Data is read from a file containing a list of fracture orientations
    % and trace lengths. Aperture is computed as a function of fracture trace
    % length. The matrix permeability is added to the fracture permeability tensor
    % to determine total permeability

    % Based on Brown & Bruhn 1996

    set(0, 'DefaultAxesFontSize', 12)
    set(0, 'DefaultTextFontSize', 10)

    % 2x2 kronecker delta function
    kronecker = diag(ones(2,1));

    % Read the fracture data file, assign variable and proceed.
    filename = input('Enter data filename: ', 's');
    fid = fopen(filename);
    data = fscanf(fid, '%g', [2 inf]);
    theta = data(1,:);
    diam = data(2,:);
    rose([theta, theta+180]*pi/180,50);

    % Enter the area of the rock face
    area = input('Enter the area of the rock mass [1.0]: ');
    if isempty(area)
        area = 1;
    end

    c0 = input('Input parameters relating aperture to length [0 0.001 100]: ');
    if isempty(c0) | (length(c0) < 3)
        c0 = [0 0.001 100]; % default: 1000 micron max, approx 900um at 100 metres
    end
    disp(c0)
    t0 = c0(1)*ones(size(diam)) + c0(2)*tanh(diam/c0(3));

    Q = input('Plot aperture distribution? [y]: ', 's');
    if isempty(Q)
        Q='y';
    end
    if Q=='y'
        subplot(121)
        plot(diam,t0*1e6,'o')
        xlabel('Fracture length')
        ylabel('Aperture [um]')
        axis('square')
        subplot(122)
        hist(t0*1e6, 50)
        xlabel('Aperture [um]')
        axis('square')
        subplot
    end

    % Set up the stress tensor (S)
    S = input('Maximum and minimal principal stresses: [0.0 0.0]: ');
    if isempty(S)
        S = [0 0];
    end

    if size(S)==[1,1]
        S = [S, S];
    end

    S = diag(S);

    orient = input('Input orientation angle of S1 [0.0]: ');
    if isempty(orient)
        orient = 0.0;
    end
    orient = -orient*pi/180;
    aij = [cos(orient) sin(orient); -sin(orient) cos(orient)];
    S = (aij*S)*aij';
    disp(S)
    
    % Enter the matrix permeability
    % This will be later added to fracture permeability.

    Kmatrix = input('Max and Min matrix permeability: [0.0 0.0]: ');
    if isempty(Kmatrix)
        Kmatrix = [0.0 0.0];
    end
    if size(Kmatrix) == [1 1]
        Kmatrix = [Kmatrix Kmatrix];
    end
    Kmatrix = diag(Kmatrix);

    orient = input('Input orientation angle of KMatrix1 [0.0]: ');
    if isempty(orient)
        orient = 0.0;
    end
    orient = -orient*pi/180;
    aij = [cos(orient) sin(orient); -sin(orient) cos(orient)];
    Kmatrix = (aij*Kmatrix)*aij';
    disp(Kmatrix)
    
    % Note here we assume that the thickness "T" is 1.0 so that the volume
    % of the rock mass is area*1.0

    % Compute the direction cosines of the pole to the fracture traces
    for i = 1:length(theta)
        pole = polvect(theta(i));
        np1 = pole(1);
        np2 = pole(2);
    end

    % Compute the 4 components of the 2D fabric tensor
    c(1,1) = sum(((diam .^2) .* np1 .* np1))/area;
    c(1,2) = sum(((diam .^2) .* np1 .* np2))/area;
    c(2,1) = sum(((diam .^2) .* np2 .* np2))/area;
    c(2,1) = c(1,2);

    % Find eigenvector and eigenvalues of the fabric tensor.
    % Note: each column vector is an eigenvector.
    [Eigenvectors, Eigenvalues] = eig(c);

    % Compute the first invariant of the fabric tensor
    F0 = trace(Eigenvalues);

    % Compute the anisotropy index Af.
    Af = abs((Eigenvalues(1,1) - Eigenvalues(2,2))/trace(Eigenvalues));

    % Plot the fabric tensor axes and scale to relative magnitude
    a = Eigenvalues(1,1);
    b = Eigenvalues(2,2);
    
    if (Eigenvalues(1,1) > Eigenvalues(2,2))
        n1 = Eigenvectors(1,1);
        n2 = Eigenvectors(2,1);
        m1 = Eigenvectors(1,2);
        m2 = Eigenvectors(2,2);
        F1 = Eigenvalues(1,1);
        F2 = Eigenvalues(2,2);
    end

    if (Eigenvalues(1,1) < Eigenvalues(2,2))
        n1 = Eigenvectors(1,2);
        n2 = Eigenvectors(2,2);
        m1 = Eigenvectors(1,2);
        m2 = Eigenvectors(2,1);
        F1 = Eigenvalues(2,2);
        F2 = Eigenvalues(1,1);
    end

    phi = getangle(n1,n2);

    Fdata = [F1, phi, F2, F0, Af];

    % Compute the directional values of the fabric tensor
    [af, rf] = dperm(c, F1);

    % Plot line in the direction of the Max principal axis.
    % Plot dashed line in directionof the Min principal axis.
    % Set line length to 0.1 if normalised length is less that 0.1 units

    hf = [n1 -n1];
    vf = [n2 -n2];
    nhf = [m1 -m1];
    nvf = [m2 -m2];
    r = F2/F1;

    if (r < 0.1)
        r = 0.1;
    end

    nhf = r .* nhf;
    nvf = r .* nvf;

    subplot
    Q = input('Which subplot for F-tensor [121]: ');
    if isempty(Q)
        Q=121;
    end
    subplot(Q)

    polar(af, F1*rf)
    hold on
    plot(F1*hf, F1*vf, F1*nhf, F1*nvf, '--')
    hold off
    axis('square')

    % Give the graph a title
    title('2D Fabric Tensor')

    % Compute the P-Tensor and then the Permeability tensor
    % Fist allow joints to slip and dilate under shear stress,
    % then compute the apeture using Welsh's joint closure law.
    
    query = input('Allow slip on joints? [y] or [n]: ','s');
    if isempty(query)
        query = 'n';
    end

    if query == 'y'
        slipstuff = input('Input the slip parametres [C D mu F] = [8.3e-6 2.41 0.6 0.001]');
        if isempty(slipstuff)
            slipstuff = [8.3e-6 2.41 0.6 0.001];
        end

        C = slipstuff(1);
        D = slipstuff(2):
        mu = slipstuff(3);
        F = slipstuff(4)
    end

    for i = 1: length(t0)
        l = [np1(i) np2(i)];
        if query == 'y'
            [t1, m0] = slipopen(t0(i), diam(i), l, S, C, D, mu, F);
            wB = sqrt(m0);
            if isempty(wB)
                wB = t0(i)/3;
            end
            if isempty(t1)
                t1 = t0(i);
            end
        else
            wB = t0(i)/3;
            t1 = t0(i);
        end

        wA = wB/2;
        t(i) = walsh(t1, l, S, wA, wB);
    end

    disp(['Mean Aperture is', num2str(1*6mean(t)), 'microns']) 
    
    % Compute the fracture volume
    fvol = sum((t .* diam));

    % Compute the four componets of the two dimensional P-tensor
    P(1,1) = sum(((t .^3) .* (diam) .* np1 .* np1)) / area;
    P(1,2) = sum(((t .^3) .* (diam) .* np1 .* np2)) / area;
    P(2,2) = sum(((t .^3) .* (diam) .* np2 .* np2)) / area;
    P(2,1) =  P(1,2);

    % Find the value of lambda based on regression of Oda's Lambda vs F0 plot
    lambda = lambfit(F0);

    % This is the computation of the permeability tensor.
    % Right Hand Side - 1st term is fracture perm., 2nd term is matrix permeability.
    KP = lambda * (trace(P)*kronecker - P) + kronecker*Kmatrix;

    % Find the eigenvalues and the eigenvectors of the permeability tensor.
    % Note: each column of 'vectors' is an eigenvector.
    [Eigenvectors, Eigenvalues] = eig(KP);

    % Compute the mean permeability
    Km = trace(Eigenvalues)/2.0;

    % =============== PLOT THE PERMEABILITY TENSOR ====================
    % Plot the permeability tensor axes and scale to relative magnitude
    a = Eigenvalues(1,1);
    b = Eigenvalues(2,2);

    if (Eigenvalues(1,1) > Eigenvalues(2,2))
        n1 = Eigenvectors(1,1);
        n2 = Eigenvectors(2,1);
        m1 = Eigenvectors(1,2);
        m2 = Eigenvectors(2,2);
        K1 = Eigenvalues(1,1);
        K2 = Eigenvalues(2,2);
    end

    if (Eigenvalues(1,1) < Eigenvalues(2,2))
        n1 = Eigenvectors(1,2);
        n2 = Eigenvectors(2,2);
        m1 = Eigenvectors(1,2);
        m2 = Eigenvectors(2,1);
        K1 = Eigenvalues(2,2);
        K2 = Eigenvalues(1,1);
    end

    phi = getangle(n1,n2);

    Kdata = [K1, phi, K2, Km, fvol];

    % Compute the directional permeabilityu and prepere the graph
    [ak, rk] = dperm(KP,K1);

    % Normalise principal tensor components, making Max valur equal to 1.0.
    % Define the axes, setup plot limits and define square plot.
    % Plot line of length 1.0 in direction of Max principal axis.
    % Plot dashed line, normalised length in direction of Min principal axis.
    % Set line length to 0.1 if normalised length is les than 0.1 units.
    h = [n1 -n1];
    v = [n2 -n2];
    nh = [m1 -m1];
    nv = [m2 -m2];
    r = K2/K1;

    if (r < 0.1)
        r = 0.1;
    end

    nh = r .* nh;
    nv = r .* nv;

    subplot
    Q = input('Which subplot for K-tensor [122]: ');
    if isempty(Q)
        Q=122;
    end
    subplot(Q)

    polar(ak, K1*rk)
    hold on
    plot(K1*h, K1*v, K1*nh, K1*nv, '--')
    hold off
    axis('square')

    % Give the graph a title
    title('2D Permeability Tensor')

    [Eigenvectors, Eigenvalues] = eig(Kmatrix);
