import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit, root_scalar

def NormProfile(profile: pd.DataFrame, save: bool = False):
    #Check wether the profile is along the X or Y axis. If not X -> Y
    if profile["IX"].iloc[0] != profile["IX"].iloc[1]:
        flag = "X"
    else:
        flag = "Y"

    #Find the values of the center of the profile
    Center_idx = np.argmin(np.abs(profile[flag]))

    D_center = profile["AbsDose"].iloc[Center_idx]
    UncD_center = profile["UncAbsDose"].iloc[Center_idx]
    E_center = profile["DepoEnergy"].iloc[Center_idx]
    UncE_center = profile["UncDepoEnergy"].iloc[Center_idx]

    #Normalize
    profile["AbsDose"] = profile["AbsDose"] / D_center * 100.
    profile["UncAbsDose"] = profile["AbsDose"] / D_center * UncD_center
    profile["DepoEnergy"] = profile["DepoEnergy"] / E_center * 100.
    profile["UncDepoEnergy"] = profile["DepoEnergy"] / E_center * UncE_center

    if save == True:
        profile.to_csv(f"Normalized {flag}-dose.txt", sep="\t", index=False, float_format="%.4E")
    return profile


def GetProfile(dose_map_path: str, input_path: str, axis: str, depth: float,
               save: bool = False):

    dose_map = pd.read_csv(
    dose_map_path, sep=r'\s+', comment='#', header=None,
    names=["X", "Y", "Z", "AbsDose", "UncAbsDose", "DepoEnergy", "UncDepoEnergy", "IX", "IY", "IZ"]
    )

    X_dims, Y_dims, Z_dims = GetDims(input_path)

    #Array initialization
    AbsDose = np.zeros([int(X_dims[2]), int(Y_dims[2]), int(Z_dims[2])]) #ev/g
    UncAbsDose = np.zeros([int(X_dims[2]), int(Y_dims[2]), int(Z_dims[2])])
    DepoEnergy = np.zeros([int(X_dims[2]), int(Y_dims[2]), int(Z_dims[2])]) #ev
    UncDepoEnergy = np.zeros([int(X_dims[2]), int(Y_dims[2]), int(Z_dims[2])])

    #Define X, Y, Z arrays
    X_bw = (X_dims[1] - X_dims[0])/int(X_dims[2]) #boxwidth
    Y_bw = (Y_dims[1] - Y_dims[0])/int(Y_dims[2])
    Z_bw = (Z_dims[1] - Z_dims[0])/int(Z_dims[2])

    X = np.linspace(X_dims[0]+X_bw/2., X_dims[1]-X_bw/2., int(X_dims[2])) #cm
    Y = np.linspace(Y_dims[0]+Y_bw/2., Y_dims[1]-Y_bw/2., int(Y_dims[2]))
    Z = np.linspace(Z_dims[0]+Z_bw/2., Z_dims[1]-Z_bw/2., int(Z_dims[2]))

    IX = np.linspace(1, int(X_dims[2]), int(X_dims[2]))
    IY = np.linspace(1, int(Y_dims[2]), int(Y_dims[2]))

    #Read columns
    AbsDose_temp = dose_map.iloc[:,3]
    UncAbsDose_temp = dose_map.iloc[:,4]
    DepoEnergy_temp = dose_map.iloc[:,5]
    UncDepoEnergy_temp = dose_map.iloc[:,6]

    #Fix the position of the axis'
    X_voxel = np.argmin(np.abs(X)) + 1
    Y_voxel = np.argmin(np.abs(Y)) + 1
    Z_voxel = np.argmin(np.abs(Z - Z_dims[0] - depth)) + 1

    #Save data in arrays
    i = 0
    k = 0

    if axis == "Y":
        while i < len(dose_map):
            if (dose_map.iloc[i,7] == X_voxel and dose_map.iloc[i,9] == Z_voxel): #X and Z are fixed. This is Y-dose at a given depth.
                AbsDose[X_voxel,k,Z_voxel] = AbsDose_temp[i]
                UncAbsDose[X_voxel,k,Z_voxel] = UncAbsDose_temp[i]
                DepoEnergy[X_voxel,k,Z_voxel] = DepoEnergy_temp[i]
                UncDepoEnergy[X_voxel,k,Z_voxel] = UncDepoEnergy_temp[i]
                k = k + 1
            i = i + 1
            if (k == Y_dims[2]):
                break
    
    #Extract data
        extracted_data = pd.DataFrame({
            "X": X[X_voxel-1],
            "Y": Y,
            "Z": Z[Z_voxel-1],
            "AbsDose": AbsDose[X_voxel,:,Z_voxel],
            "UncAbsDose": UncAbsDose[X_voxel,:,Z_voxel],
            "DepoEnergy": DepoEnergy[X_voxel,:,Z_voxel],
            "UncDepoEnergy": UncDepoEnergy[X_voxel,:,Z_voxel],
            "IX": X_voxel,
            "IY": IY,
            "IZ": Z_voxel,
            })

        if save == True:
            extracted_data.to_csv(f"{axis}-dose at {depth}cm.txt", sep="\t", index=False, float_format="%.4E")
        return extracted_data
    
    if axis == "X":
        while i < len(dose_map):
            if (dose_map.iloc[i,8] == Y_voxel and dose_map.iloc[i,9] == Z_voxel): #Y and Z are fixed. This is X-dose at a given depth.
                AbsDose[k,Y_voxel,Z_voxel] = AbsDose_temp[i]
                UncAbsDose[k,Y_voxel,Z_voxel] = UncAbsDose_temp[i]
                DepoEnergy[k,Y_voxel,Z_voxel] = DepoEnergy_temp[i]
                UncDepoEnergy[k,Y_voxel,Z_voxel] = UncDepoEnergy_temp[i]
                k = k + 1
            i = i + 1
            if (k == X_dims[2]):
                break
        
        extracted_data = pd.DataFrame({
            "X": X,
            "Y": Y[Y_voxel-1],
            "Z": Z[Z_voxel-1],
            "AbsDose": AbsDose[:,Y_voxel,Z_voxel],
            "UncAbsDose": UncAbsDose[:,Y_voxel,Z_voxel],
            "DepoEnergy": DepoEnergy[:,Y_voxel,Z_voxel],
            "UncDepoEnergy": UncDepoEnergy[:,Y_voxel,Z_voxel],
            "IX": IX,
            "IY": Y_voxel,
            "IZ": Z_voxel,
            })
        
        if save == True:
            extracted_data.to_csv(f"{axis}-dose at {depth}cm.txt", sep="\t", index=False, float_format="%.4E")
        return extracted_data


def GetDims(input_path):
    # Verify that the input file has a cartesian grid
    GRIDX_flag = False
    GRIDY_flag = False
    GRIDZ_flag = False

    X_dims = np.zeros(3)
    Y_dims = np.zeros(3)
    Z_dims = np.zeros(3)

    with open(input_path, "r", encoding="utf-8") as input_file:
        for num_linea, linea in enumerate(input_file, start=1):
            if "GRIDX" in linea:
                split = linea.split()
                X_dims = float(split[1]), float(split[2]), float(split[3])
                GRIDX_flag = True
            if "GRIDY" in linea:
                split = linea.split()
                Y_dims = float(split[1]), float(split[2]), float(split[3])
                GRIDY_flag = True
            if "GRIDZ" in linea:
                split = linea.split()
                Z_dims = float(split[1]), float(split[2]), float(split[3])
                GRIDZ_flag = True
    
    if GRIDX_flag == False or GRIDY_flag == False or GRIDZ_flag == False:
        return print("Error: Non-cartesian grid in phantom")

    # Returns 3-dimensional arrays for all coordinates: starting point, ending point, number of bins
    return X_dims, Y_dims, Z_dims


def PlotProfile(profile: pd.DataFrame, norm: bool = True):
    
    fig, ax = plt.subplots(1, 1, figsize=(5, 5))

    #Check wether the profile is along the X or Y axis. If not X -> Y
    if profile["IX"].iloc[0] != profile["IX"].iloc[1]:
        flag = "X"
    else:
        flag = "Y"

    #Normalize the plot if specified
    if norm == True:
        profile = NormProfile(profile)
        ax.set_ylabel('Relative absorbed dose (%)')
    else:
        ax.set_ylabel('Absorbed dose (ev/g)')

    #Plot
    ax.grid(True)
    ax.plot(profile[flag], profile["AbsDose"], linewidth=1, color='red')
    ax.errorbar(profile[flag], profile["AbsDose"], profile["UncAbsDose"], fmt='o', capsize=2, markersize=2, color='red')
    
    ax.set_title(f'Dose profile along {flag}')
    ax.set_xlabel('Distance to central axis (cm)')

    return plt.show()


def PlotZdose(zdose_path: str, input_path: str, norm: bool = True):

    fig, ax = plt.subplots(1, 1, figsize=(5, 5))
    zdose = pd.read_csv(zdose_path, sep=r'\s+', comment='#', header=None, names=["Z", "AbsDose", "UncAbsDose"])
    X_dims, Y_dims, Z_dims = GetDims(input_path)

    #Normalize the plot if specified
    if norm == True:
        zdose = NormZdose(zdose)
        ax.set_ylabel('Percentage depth dose (PDD) (%)')
    else:
        ax.set_ylabel('Absorbed dose (ev/g)')

    #Plot
    ax.grid(True)
    ax.plot(zdose["Z"] - Z_dims[0], zdose["AbsDose"], linewidth=1, color='red')
    ax.errorbar(zdose["Z"] - Z_dims[0], zdose["AbsDose"], zdose["UncAbsDose"], fmt='o', capsize=2, markersize=2, color='red')

    ax.set_title(f'Dose curve along Z axis')
    ax.set_xlabel('Depth (cm)')

    return plt.show()


def NormZdose(zdose: pd.DataFrame, save: bool = False):
    #Find dose maximum
    max_idx = np.argmax(zdose["AbsDose"])

    AbsDose_max = zdose["AbsDose"].iloc[max_idx]
    UncAbsDose_max = zdose["UncAbsDose"].iloc[max_idx]

    #Normalize
    zdose["AbsDose"] = zdose["AbsDose"] / AbsDose_max * 100.
    zdose["UncAbsDose"] = zdose["AbsDose"] / AbsDose_max * UncAbsDose_max

    if save == True:
        zdose.to_csv(f"Normalized profile.txt", sep="\t", index=False, float_format="%.4E")
    return zdose


def CalcPhotonQ(zdose_path: str, input_path: str, iter: int = 1000):
    #Calculates the quality of a photon beam: TPR_20,10
    #Find the position of 20cm (a) and 10cm (b) and store values
    zdose = pd.read_csv(zdose_path, sep=r'\s+', comment='#', header=None, names=["Z", "AbsDose", "UncAbsDose"])
    X_dims, Y_dims, Z_dims = GetDims(input_path)

    a_idx = np.argmin(np.abs(zdose["Z"] - Z_dims[0] - 20.))
    b_idx = np.argmin(np.abs(zdose["Z"] - Z_dims[0] - 10.))

    m = np.zeros([2,2])

    m[0,0] = zdose["AbsDose"].iloc[a_idx]
    m[0,1] = zdose["UncAbsDose"].iloc[a_idx]
    m[1,0] = zdose["AbsDose"].iloc[b_idx]
    m[1,1] = zdose["UncAbsDose"].iloc[b_idx]

    #Calculate TPR_20,10. Uncertainty is calculated by Monte Carlo
    Q = np.zeros(iter)

    for i in range(iter):
        a_temp = np.random.normal(loc=m[0,0], scale=m[0,1]/3.0)
        b_temp = np.random.normal(loc=m[1,0], scale=m[1,1]/3.0)

        ratio = a_temp / b_temp
        Q[i] = 1.2661*ratio - 0.0595

    Q_avg = np.average(Q)
    Q_std = 3.0*np.std(Q)

    return Q_avg, Q_std


def CalcFlat(profile: pd.DataFrame, field: float, iter: int = 1000):

    #Check wether the profile is along the X or Y axis. If not X -> Y
    if profile["IX"].iloc[0] != profile["IX"].iloc[1]:
        flag = "X"
    else:
        flag = "Y"

    F = np.zeros(iter)
    RandomD = np.zeros(iter)

    #Flatness is calculated over the central 80% of the original square beam field
    lim = field/2.0 * 0.8

    #Find the index that marks the beginning and end of said 80%
    start_idx = np.argmin(np.abs(profile[flag] + lim))
    end_idx = np.argmin(np.abs(profile[flag] - lim))


    #Calculation loop
    for i in range(iter):
        RandomD = np.random.normal(loc=profile["AbsDose"],scale=profile["UncAbsDose"]/3.0)

        #Find the dose maximum and minimum within said 80%
        D_max = np.max(RandomD[start_idx:end_idx])
        D_min = np.min(RandomD[start_idx:end_idx])

        #Calculate flatness
        F[i] = (D_max - D_min) / (D_max + D_min)

    F_avg = np.average(F)
    F_std = 3.0*np.std(F)
    
    return F_avg, F_std


def CalcSym(profile: pd.DataFrame, field: float, iter: int = 1000):
    #Check wether the profile is along the X or Y axis. If not X -> Y
    if profile["IX"].iloc[0] != profile["IX"].iloc[1]:
        flag = "X"
    else:
        flag = "Y"

    S = np.zeros(iter)
    RandomD = np.zeros(iter)

    #Flatness is calculated over the central 90% of the original square beam field
    lim = field/2.0 * 0.9

    #Find the index that marks the beginning and end of said 80%
    start_idx = np.argmin(np.abs(profile[flag] + lim))
    zero_idx = np.argmin(np.abs(profile[flag]))
    end_idx = np.argmin(np.abs(profile[flag] - lim))
    steps = profile[flag]

    #Calculation loop
    for i in range(iter):
        RandomD = np.random.normal(loc=profile["AbsDose"],scale=profile["UncAbsDose"]/3.0)

        #Calculate left and right integration areas
        Aleft = np.trapezoid(RandomD[start_idx:zero_idx], steps[start_idx:zero_idx])
        Aright = np.trapezoid(RandomD[zero_idx:end_idx], steps[zero_idx:end_idx])

        #Calculate symmetry
        S[i] = (Aleft - Aright)/(Aleft + Aright)

    S_avg = np.average(S)
    S_std = 3.0*np.std(S)
    
    return S_avg, S_std


def CalcRW50(profile: pd.DataFrame, field: float, plot: bool = True):
    profile = NormProfile(profile)

    #Check wether the profile is along the X or Y axis. If not X -> Y
    if profile["IX"].iloc[0] != profile["IX"].iloc[1]:
        flag = "X"
    else:
        flag = "Y"

    #Functions that will shape the dose profile gradients
    def LSigmoid(x, r, h, k, d, c):
        LS = h/(1+np.exp((-x-r)/k)) - d*x + c
        return LS

    def RSigmoid(x, r, h, k, d, c):
        RS = h/(1+np.exp((x-r)/k)) + d*x + c
        return RS

    #Calculate integration limits: +-4 from geometric field limits
    a = field/2.0
    left_lim = np.array([-a - 4., -a + 4.])
    right_lim = np.array([a - 4., a + 4.])

    #Find the indeces for those spots
    left_lim_idx = np.array([np.argmin(np.abs(profile[flag] - left_lim[0])), np.argmin(np.abs(profile[flag] - left_lim[1]))])
    right_lim_idx = np.array([np.argmin(np.abs(profile[flag] - right_lim[0])), np.argmin(np.abs(profile[flag] - right_lim[1]))])

    #Fitting
    condini = np.array([a + 2., 100., 0.2, -1.0, 15.])
    Params_L, Covar_L = curve_fit(LSigmoid, profile[flag].iloc[left_lim_idx[0]:left_lim_idx[1]], profile["AbsDose"].iloc[left_lim_idx[0]:left_lim_idx[1]], p0=condini)
    Params_R, Covar_R = curve_fit(RSigmoid, profile[flag].iloc[right_lim_idx[0]:right_lim_idx[1]], profile["AbsDose"].iloc[right_lim_idx[0]:right_lim_idx[1]], p0=condini)

    #Plot if specified
    if plot == True:
        fig, ax = plt.subplots(1, 1, figsize=(5, 5))
        x_axisL = profile[flag].iloc[left_lim_idx[0]:left_lim_idx[1]]
        x_axisR = profile[flag].iloc[right_lim_idx[0]:right_lim_idx[1]]
        ax.grid(True)
        ax.plot(x_axisL, LSigmoid(x_axisL, Params_L[0], Params_L[1], Params_L[2], Params_L[3], Params_L[4]),linewidth=2, color='blue', label="Ajuste")
        ax.plot(x_axisR, RSigmoid(x_axisR, Params_R[0], Params_R[1], Params_R[2], Params_R[3], Params_R[4]),linewidth=2, color='blue')
        ax.errorbar(profile[flag], profile["AbsDose"], profile["UncAbsDose"], fmt='o', capsize=2, markersize=2, color='red', label='Datos')
        ax.set_ylabel('Relative absorbed dose (%)')
        ax.set_title(f'Dose profile along {flag}')
        ax.set_xlabel('Distance to central axis (cm)')
        ax.legend(loc='best')
        plt.show()

    #Calculation of RW50
    f = lambda x: LSigmoid(x, Params_L[0], Params_L[1], Params_L[2], Params_L[3], Params_L[4]) - 50.
    g = lambda x: RSigmoid(x, Params_R[0], Params_R[1], Params_R[2], Params_R[3], Params_R[4]) - 50.

    solL = root_scalar(f, bracket=[-field, -2.5])  # bracket requiere que g(a) y g(b) tengan signos opuestos
    solR = root_scalar(g, bracket=[2.5, field]) 

    RW50 = solR.root - solL.root
    Center = (solR.root + solL.root)/2

    return RW50, Center









