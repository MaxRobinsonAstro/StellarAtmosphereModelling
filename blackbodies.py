import numpy as np
import matplotlib.pyplot as plt

h = 6.62607015e-27  # in erg cgs
c = 2.99792458e10  
k = 1.380649e-16

def planck_law(wavelength, temperature):
    """Planck's Law gives the blackbody curve"""
    exponent = (h * c) / (wavelength * 1e-7 * k * temperature)
    sr = (2 * h * c**2) / ((wavelength*1e-7)**5 * (np.exp(exponent) - 1))
    return sr

wavelength = np.linspace(1, 2500, 1000)
temps = np.arange(3000, 11000, 1000)

plt.style.use('default')
plt.rcParams.update({
    'text.usetex' : True,
    'font.family' : 'serif',
    'font.serif' : 'cmr10',
    'axes.formatter.use_mathtext' : True,
    'axes.unicode_minus' : False,
    'font.size' : 12 })

colours = ['red', 'tomato', 'orange', 'yellow', 'skyblue', 'deepskyblue', 'blue', 'darkblue']

plt.figure(figsize = (9,5))
for i in range(len(temps)):
    F = planck_law(wavelength, temps[i])
    plt.plot(wavelength, F, color = colours[i])
    plt.text(wavelength[np.argmax(F)], 1.1 * np.max(F), f'T = {temps[i]}K', color = colours[i])
plt.text(1200, 1e15, r'$F(\lambda, T) = \frac{2hc^2}{\lambda ^5} \frac{1}{e^{\frac{hc}{\lambda k_B T}} - 1}$', fontsize = 20)
plt.yscale('log')
plt.ylim(0.7e13,6e15)
plt.xlim(0,2500)
plt.xlabel(r'$\lambda$ (nm)')
plt.ylabel(r'$log(F(\lambda, T))$ (arb units)')

plt.savefig("GitHub/StellarAtmosphereModelling/figures/Blackbodies.svg", bbox_inches = 'tight')

plt.show()