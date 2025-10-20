import pandas as pd
import numpy as np
from scipy.special import voigt_profile
import matplotlib.pyplot as plt


data=pd.read_csv("Stuff/TheoreticalSpectrum_Ba.csv", delimiter=",")

energy=data['Energy_keV'].values
rel_intesity=data['Intensity_percent'].values/100


def voigt(energy, center, sigma_g, sigma_l):
    return voigt_profile(energy - center, sigma_g, sigma_l)

x=np.linspace(0, 500, 10000)
spectrum=np.zeros_like(x)
for e, inten in zip(energy, rel_intesity):
    spectrum += inten * voigt(x, e, 5, 0.04/2.35 * e)

plt.figure(figsize=(10,6))
colormap = plt.get_cmap("tab10")
for i, e in enumerate(energy):
    plt.axvline(e, linestyle='--', alpha=0.5,label=f'{e} keV', color=colormap(i))
plt.plot(x, spectrum)
plt.xlabel("Energy (keV)")
plt.ylabel("Relative Intensity (a.u.)")
plt.title("Theoretical Gamma Spectrum")
plt.grid()
plt.legend()
plt.show()
