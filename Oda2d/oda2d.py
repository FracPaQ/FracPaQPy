import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

from dperm import dperm
from getangle import getangle
from lambfit import lambfit
from polvect import polvect
from slipopen import slipopen
from walsh import walsh


def oda2d():
    # 2D Fabric and Permeability Tensor for fractured rocks.
    # Data is read from a file containing a list of fracture orientations
    # and trace lengths. Aperture is computed as a function of fracture trace
    # length. The matrix permeability is added to the fracture permeability tensor
    # to determine total permeability

    # Based on Brown & Bruhn 1996

    # Setting default font sizes for plots
    plt.rcParams['axes.titlesize'] = 12
    plt.rcParams['axes.labelsize'] = 12
    plt.rcParams['xtick.labelsize'] = 10
    plt.rcParams['ytick.labelsize'] = 10

    # 2x2 kronecker delta function
    kronecker = np.eye(2)

    # Read the fracture data file, assign variable and proceed.
    filename = input('Enter data filename: ')
    data = np.loadtxt(filename).T
    theta, diam = data[0], data[1]

    # TODO: Implement rose diagram
    # rose([theta, theta+180]*np.pi/180,50)

    # Enter the area of the rock face
    area = input('Enter the area of the rock mass [1.0]: ')
    area = float(area) if area else 1.0

    c0_string = input('Input parameters relating aperture to length [0.0 0.001 100]: ')
    c0_string = c0_string.replace('[', '').replace(']', '')  # Remove unwanted brackets
    c0 = [float(val) for val in c0_string.split()]


    if not c0 or len(c0) < 3:
        c0 = [0, 0.001, 100]  # default: 1000 micron max, approx 900um at 100 metres
    print(c0)
    t0 = c0[0] * np.ones_like(diam) + c0[1] * np.tanh(diam/c0[2])

    Q = input('Plot aperture distribution? [y]: ')
    if not Q:
        Q = 'y'
    if Q.lower() == 'y':
        fig, ax = plt.subplots(1,2)
        ax[0].scatter(diam, t0*1e6)
        ax[0].set_xlabel('Fracture length')
        ax[0].set_ylabel('Aperture [um]')
        #plt.axis('equal')

        ax[1].hist(t0*1e6, bins=50)
        ax[1].set_xlabel('Aperture [um]')
        #plt.axis('equal')

        plt.show()

    # Set up the stress tensor (S)
    S = input('Maximum and minimal principal stresses: [0.0 0.0]: ')
    S = [float(val) for val in S.split()] if S else [0.0, 0.0]

    if len(S) == 1:
        S = [S[0], S[0]]

    S = np.diag(S)

    orient = input('Input orientation angle of S1 [0.0]: ')
    orient = -float(orient) * np.pi / 180 if orient else 0.0
    aij = np.array([[np.cos(orient), np.sin(orient)], [-np.sin(orient), np.cos(orient)]])
    S = aij @ S @ aij.T
    print(S)

    # Enter the matrix permeability
    # This will be later added to fracture permeability.

    Kmatrix = input('Max and Min matrix permeability: [0.0 0.0]: ')
    Kmatrix = [float(val) for val in Kmatrix.split()] if Kmatrix else [0.0, 0.0]

    if len(Kmatrix) == 1:
        Kmatrix = [Kmatrix[0], Kmatrix[0]]

    Kmatrix = np.diag(Kmatrix)

    orient = input('Input orientation angle of KMatrix1 [0.0]: ')
    orient = -float(orient) * np.pi / 180 if orient else 0.0
    aij = np.array([[np.cos(orient), np.sin(orient)], [-np.sin(orient), np.cos(orient)]])
    Kmatrix = aij @ Kmatrix @ aij.T
    print(Kmatrix)


    # Compute the direction cosines of the pole to the fracture traces
    for i in range(len(theta)):
        pole = polvect(theta[i])
        np1 = pole[0]
        np2 = pole[1]

    # Compute the 4 components of the 2D fabric tensor
    c = np.zeros((2,2))
    c[0,0] = sum((diam**2) * np1 * np1)/area
    c[0,1] = sum((diam**2) * np1 * np2)/area
    c[1,1] = sum((diam**2) * np2 * np2)/area
    c[1,0] = c[0,1]

    # Find eigenvector and eigenvalues of the fabric tensor.
    Eigenvalues, Eigenvectors = np.linalg.eig(c)

    Eigenvalues = np.diag(Eigenvalues)

    # Compute the first invariant of the fabric tensor
    F0 = np.trace(Eigenvalues)

    # Compute the anisotropy index Af.
    Af = abs((Eigenvalues[0,0] - Eigenvalues[1,1]) / np.trace(Eigenvalues))

    # Plot the fabric tensor axes and scale to relative magnitude
    a = Eigenvalues[0,0]
    b = Eigenvalues[1,1]

    if a > b:
        n1, n2 = Eigenvectors[:,0]
        m1, m2 = Eigenvectors[:,1]
        F1 = a
        F2 = b
    else:
        n1, n2 = Eigenvectors[:,1]
        m1, m2 = Eigenvectors[:,0]
        F1 = b
        F2 = a

    phi = getangle(n1, n2)

    Fdata = [F1, phi, F2, F0, Af]

    # Compute the directional values of the fabric tensor
    af, rf = dperm(c, F1)

    # Plot line in the direction of the Max principal axis.
    hf = [n1, -n1]
    vf = [n2, -n2]
    nhf = [m1, -m1]
    nvf = [m2, -m2]
    r = F2/F1

    if r < 0.1:
        r = 0.1

    nhf = r * np.array(nhf)
    nvf = r * np.array(nvf)

    

    Q = input('Which subplot for F-tensor [1]]: ')
    if not Q:
      Q = 0
    fig, ax = plt.subplots(1, 2, subplot_kw=dict(projection='polar', theta_direction=-1), figsize=(10, 5))
    ax[Q].set_theta_zero_location("N")
    ax[Q].plot(af, F1*rf)
    ax[Q].plot(F1*np.array(hf), F1*np.array(vf), F1*nhf, F1*nvf, '--')
    ax[Q].set_title('2D Fabric Tensor')


    # Fist allow joints to slip and dilate under shear stress,
    # then compute the aperture using Welsh's joint closure law.

    query = input('Allow slip on joints? [y] or [n]: ')
    if not query:
        query = 'n'

    if query == 'y':
        slipstuff = input('Input the slip parameters [C D mu F] = [8.3e-6 2.41 0.6 0.001]')
        if not slipstuff:
            slipstuff = [8.3e-6, 2.41, 0.6, 0.001]
        else:
            slipstuff = list(map(float, slipstuff.split()))

        C, D, mu, F = slipstuff

    # Initialize t
    t = [0.0] * len(t0)

    for i in range(len(t0)):
        l = [np1, np2]
        if query == 'y':
            t1, m0 = slipopen(t0[i], diam[i], l, S, C, D, mu, F) 
            wB = np.sqrt(m0)
            if wB is None:
                wB = t0[i]/3
            if t1 is None:
                t1 = t0[i]
        else:
            wB = t0[i]/3
            t1 = t0[i]

        wA = wB / 2
        t[i] = walsh(t1, l, S, wA, wB)

    print(f"Mean Aperture is {np.mean(t) * 6} microns")

    # Compute the fracture volume
    fvol = np.sum(t * diam)

    # Convert lists to numpy arrays for element-wise operations
    t_array = np.array(t)
    diam_array = np.array(diam)
    np1_array = np.array(np1)
    np2_array = np.array(np2)

    # Compute the four components of the two-dimensional P-tensor
    P = np.zeros((2,2))
    P[0,0] = np.sum((t_array**3 * diam_array * np1_array * np1_array)) / area
    P[0,1] = np.sum((t_array**3 * diam_array * np1_array * np2_array)) / area
    P[1,1] = np.sum((t_array**3 * diam_array * np2_array * np2_array)) / area
    P[1,0] = P[0,1]


    # Find the value of lambda based on regression of Oda's Lambda vs F0 plot
    lambda_val = lambfit(F0)  # Define the function 'lambfit' accordingly

    # This is the computation of the permeability tensor.
    kronecker = np.eye(2)
    KP = lambda_val * (np.trace(P) * kronecker - P) + kronecker @ Kmatrix

    # Find the eigenvalues and the eigenvectors of the permeability tensor.
    Eigenvalues, Eigenvectors = np.linalg.eig(KP)

    Eigenvalues = np.diag(Eigenvalues)

    # Compute the mean permeability
    if Eigenvalues.ndim == 1:
        Km = np.sum(Eigenvalues) / 2.0
    else:
        Km = np.trace(Eigenvalues) / 2.0


    # =============== PLOT THE PERMEABILITY TENSOR ====================

    a = Eigenvalues[0, 0]
    b = Eigenvalues[1, 1]

    if Eigenvalues[0, 0] > Eigenvalues[1, 1]:
        n1 = Eigenvectors[0, 0]
        n2 = Eigenvectors[1, 0]
        m1 = Eigenvectors[0, 1]
        m2 = Eigenvectors[1, 1]
        K1 = Eigenvalues[0, 0]
        K2 = Eigenvalues[1, 1]
    elif Eigenvalues[0, 0] < Eigenvalues[1, 1]:
        n1 = Eigenvectors[0, 1]
        n2 = Eigenvectors[1, 1]
        m1 = Eigenvectors[0, 1]
        m2 = Eigenvectors[1, 0]
        K1 = Eigenvalues[1, 1]
        K2 = Eigenvalues[0, 0]

    phi = getangle(n1, n2)

    Kdata = [K1, phi, K2, Km, fvol]

    ak, rk = dperm(KP, K1)

    h = np.array([n1, -n1])
    v = np.array([n2, -n2])
    nh = np.array([m1, -m1])
    nv = np.array([m2, -m2])
    r = K2 / K1

    if r < 0.1:
        r = 0.1

    nh = r * nh
    nv = r * nv

    Q = input('Which subplot for K-tensor [1]: ')
    if not Q:
        Q = 1

    ax[Q].set_theta_zero_location("N")
    ax[Q].plot(ak, K1 * rk)
    ax[Q].plot(K1 * h, K1 * v, K1 * nh, K1 * nv, '--')
    ax[Q].set_title('2D Permeability Tensor')
    
    plt.gca().set_aspect('equal', adjustable='box')  # To set axis 'square'
    plt.show()

    Eigenvalues, Eigenvectors = np.linalg.eig(Kmatrix)


if __name__ == '__main__':
    oda2d()

