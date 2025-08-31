import Beam_tools as beam

"""These functions are meant to work with the Penelope outputs from a simulation of a Clinical LINAC.
The only requirements are:
    * That the phantom in the geometry has a cartesian grid of any size and number of bins.
    * That the beam is directed in the Z direction
    * That the phantom is symmetric in both X and Y directions around Z axis
Necessary inputs for these functions:
    * Cartesian 3d-dose-map.dat file
    * Penelope input file
    * Z-dose file
Utilities:
    * GetProfile: Obtain dose profile (X or Y) at any depth
    * NormProfile: Normalize dose and absorbed energy data to center of profile
    * PlotProfile: Quickly plot the obtained profile
    * CalcFlat: Calculate flatness of profile, as defined in Podgorsak's Radiation Oncology Physics
    * CalcSym: Calculate symmetry of profile, as defined in Podgorsak's Radiation Oncology Physics
    * CalcRW50: Calculate radiological width of profile as the separation between the points of 50% dose
        Calculate center of profile as the midpoint of the segment that separates the points of 50% dose
    * NormZdose: Normalizes the Z-dose curve to the maximum dose
    * PlotZdose: Quickly plot Z-dose file
    * CalcPhotonQ: Calculates TPR20,10, as defined in IAEA's Technical Reports nº398
Notes:
    * CalcRW50 might fail at deep depths given that the fitting function is slightly complicated
    * All uncertainties all 3sigma and calculated by Monte Carlo"""

#Necessary inputs
map = "3d-dose-map.dat"
input = "accelV3mod.in"
zdose = "z-dose.dat"
field = 20. #cm
depth = 10. #cm
axis = "Y" #Either X or Y

#3d-dose-map utilities
#A dose profile at a given depth and axis
profile = beam.GetProfile(map, input, axis, depth, False) #Can be saved as a file by changing boolean

#The profile can be quickly plotted
beam.PlotProfile(profile, True) #Can show unnormalized data by changing boolean

#The profile can also be normalized to the dose value at the center of the profile
profile_norm = beam.NormProfile(profile, False) #Can be saved as a file by changing boolean

#Calculate the flatness of the profile
F_avg, F_std = beam.CalcFlat(profile, field)
print(f"Flatness of profile: {F_avg:.2g} +- {F_std:.2g}")

#Calculate the symmetry of the profile
S_avg, S_std = beam.CalcSym(profile, field)
print(f"Symmetry of profile: {S_avg:.2g} +- {S_std:.2g}")

#Calculate the radiological width of the profile and the position of its center
RW50, Center = beam.CalcRW50(profile, field, True)
print(f"Radiological width: {RW50:.2f}cm \n Center: {Center:.2g}cm")

#z-dose utilities 
#Quickly plot the z-dose curve
beam.PlotZdose(zdose, input)

#Calculate photom beam quality
Q_avg, Q_std = beam.CalcPhotonQ(zdose, input)
print(f"Photon beam quality: {Q_avg:.2g} +- {Q_std:.2g}")
