import numpy as np
import matplotlib.pyplot as plt
from astropy.io import fits
from scipy import special
from scipy import stats
from scipy.integrate import trapezoid
import pandas as pd
import sys
from pathlib import Path

h = 6.62607015e-27  # in erg cgs
c = 2.99792458e10  
k = 1.380649e-16

def planck_law(wavelength, temperature, dist):
    """Planck's Law gives the blackbody curve"""
    exponent = (h * c) / (wavelength * 1e-7 * k * temperature)
    sr = (1 / (4 * np.pi * (dist * 3.0857e10)**2)) * (2 * h * c**2) / ((wavelength*1e-7)**5 * (np.exp(exponent) - 1))
    return sr



def dimm(w, f, sigma_dimm, airmass, width):
    """Calculates T (slit loss factor"""
    sigma_lam = sigma_dimm * (w/500)**(-0.2) * airmass**(0.6)
    T = special.erf(np.sqrt(np.log(2)) * width / sigma_lam)
    return f / T

plt.style.use('default')
plt.rcParams.update({
    'text.usetex' : True,
    'font.family' : 'serif',
    'font.serif' : 'cmr10',
    'axes.formatter.use_mathtext' : True,
    'axes.unicode_minus' : False,
    'font.size' : 12 })

df = pd.read_pickle('OneDrive - Maynooth University/Project/df_Iglesias.pkl')



count = 0

before = []
after = []
S_array = []

for name in df['Name']:
    
    star = df.loc[df['Name'] == name].iloc[0]
    
    f_UVB = star['UVB']
    f_VIS = star['VIS']
    f_NIR = star['NIR']
    
    dimm_UVB = star['DIMM_UVB']
    dimm_VIS = star['DIMM_VIS']
    dimm_NIR = star['DIMM_NIR']
    
    waves, fluxes, e = [], [], [] #2d arrays for wavelength, flux and error
    
    if pd.isna(f_UVB) == False and pd.isna(f_VIS) == False and pd.isna(f_NIR) == False \
    and pd.isna(dimm_UVB) == False and pd.isna(dimm_VIS) == False and pd.isna(dimm_NIR) == False:

        with fits.open(f_UVB) as s:
            data = s[1].data #data is contained in first extension
            waves.append(data['WAVE'][0])
            fluxes.append(data['FLUX'][0])
            e.append(data['ERR'][0])
            
            #date = s[0].header['DATE']
            #date_obs = s[0].header['DATE-OBS']
            #obj = s[0].header['OBJECT']
            #start = s[0].header['MJD-OBS']
            #end = s[0].header['MJD-END']
            airmass1 = s[0].header['HIERARCH ESO TEL AIRM START']
            airmass2 = s[0].header['HIERARCH ESO TEL AIRM END']
            #seeing1 = s[0].header['HIERARCH ESO TEL AMBI FWHM START']
            #seeing2 = s[0].header['HIERARCH ESO TEL AMBI FWHM END']
            
        with fits.open(f_VIS) as s:
            data = s[1].data #data is contained in first extension
            waves.append(data['WAVE'][0])
            fluxes.append(data['FLUX'][0])
            e.append(data['ERR'][0])
        
        with fits.open(f_NIR) as s:
            data = s[1].data #data is contained in first extension
            waves.append(data['WAVE'][0])
            fluxes.append(data['FLUX'][0])
            e.append(data['ERR'][0])
    
        SpType = star['SpType']
    
        colours = ['blue','green','red']
        text = ['UVB', 'VIS', 'NIR']
        plt.figure(figsize=(12,5))
        maxi = 1.2 * np.max(fluxes[0])
        for i in range(3):
            plt.plot(waves[i],fluxes[i],linewidth = 0.1, color = colours[i])
            plt.axvspan(waves[i][0], waves[i][-1], color = colours[i], alpha = 0.1)
            mid = (waves[i][0] + waves[i][-1]) / 2
            plt.text(mid, 0.95 * maxi, text[i], horizontalalignment = 'center', color = colours[i])
        plt.ylim(0, maxi)
        plt.xlim(200,2500)
        plt.xlabel(r'Wavelength (nm)')
        plt.ylabel(r'Flux ($erg\ cm^{-2} s^{-1} \AA^{-1}$)')
        plt.title(f'{SpType} type star {name}')
        
        arg1 = np.argmin(np.abs(waves[1] - waves[0][-1])) #index of VIS arm with same wavelength as last wavelength of UVB arm
        waves[1] = waves[1][arg1:] #all VIS arrays from arg1 onward
        fluxes[1] = fluxes[1][arg1:]
        e[1] = e[1][arg1:]
    
        arg2 = np.argmin(np.abs(waves[2] - waves[1][-1])) #index of NIR arm with same wavelength as last wavelength of VIS arm
        waves[2] = waves[2][arg2:]  #all NIR arrays from arg1 onward
        fluxes[2] = fluxes[2][arg2:]
        e[2] = e[2][arg2:]
    
        o = 300
        waves[0] = waves[0][o:]
        fluxes[0] = fluxes[0][o:]
        e[0] = e[0][o:]
    
        wave = np.concatenate(waves) #concatenating each arm into one array
        flux = np.concatenate(fluxes)
        err = np.concatenate(e)
    
    
        airmass = (airmass2 + airmass1) / 2
    
    
        fluxes_slitloss = fluxes.copy()
        fluxes_slitloss[0] = dimm(waves[0], fluxes_slitloss[0], dimm_UVB, airmass, 1) #applying DIMM seeing to the fluxes for different slit widths on each arm
        fluxes_slitloss[1] = dimm(waves[1], fluxes_slitloss[1], dimm_VIS, airmass, 0.9)
        fluxes_slitloss[2] = dimm(waves[2], fluxes_slitloss[2], dimm_NIR, airmass, 0.6)
    
        flux_slitloss = np.concatenate(fluxes_slitloss)
    
        diff1 = np.abs((fluxes[0][-1] - fluxes[1][0]) / fluxes[0][-1] * 100) #percentage difference between arms
        diff2 = np.abs((fluxes[1][-1] - fluxes[2][0]) / fluxes[1][-1] * 100)
        before.append(diff1)
        print(f'Before Slitloss UVB-VIS: {diff1:.2f}%, VIS-NIR: {diff2:.2f}%')
    
        diff1 = np.abs((fluxes_slitloss[0][-1] - fluxes_slitloss[1][0]) / fluxes_slitloss[0][-1] * 100) #percentage difference between arms
        diff2 = np.abs((fluxes_slitloss[1][-1] - fluxes_slitloss[2][0]) / fluxes_slitloss[1][-1] * 100)
        after.append(diff1)
        print(f'After Slitloss UVB-VIS: {diff1:.2f}%, VIS-NIR: {diff2:.2f}%')
    
        B_mag = star['BTmag']
        V_mag = star['VTmag']
        R_mag = star['Rmag']
    
        print('Catalogue:')
        print(f'BTmag: {B_mag}')
        print(f'VTmag: {V_mag}')
        print(f'Rmag: {R_mag}')
    
        filters = ['OneDrive - Maynooth University/Project/BESSEL_B.fit',
                   'OneDrive - Maynooth University/Project/BESSEL_V.fit',
                   'OneDrive - Maynooth University/Project/BESSEL_R.fit']
        names = ['B', 'V', 'R']
    
        transmit_f = []
    
        for i in range(len(filters)):
            with fits.open(filters[i]) as s:
                transmit_f.append(s[0].data)
                wave_f = np.linspace(375,740,len(transmit_f[i]))
    
        T_lam = transmit_f[0] + transmit_f[1] + transmit_f[2] 
    
        flux_binned = np.zeros(len(wave_f))
        min_phot = np.where(wave == 375)[0][0]
        max_phot = np.where(wave == 740)[0][0]
        flux_binned, wave_binned, binnumber = stats.binned_statistic(wave[min_phot:max_phot], flux_slitloss[min_phot:max_phot], bins = len(wave_f), statistic = 'mean')
    
        for j in range(len(wave_binned) - 1):
            wave_binned[j] = (wave_binned[j] + wave_binned[j+1]) / 2
        wave_binned = wave_binned[:-1]
    
        magB = -2.5 * np.log10((trapezoid(flux_binned * transmit_f[0])/trapezoid(transmit_f[0])) / 632.5e-11)
        magV = -2.5 * np.log10((trapezoid(flux_binned * transmit_f[1])/trapezoid(transmit_f[1])) / 363.1e-11)
        magR = -2.5 * np.log10((trapezoid(flux_binned * transmit_f[2])/trapezoid(transmit_f[2])) / 217.7e-11)
          
        print('Calculated:')
        print(f'Bmag: {magB}')
        print(f'Vmag: {magV}')
        print(f'Rmag: {magR}')
    
        S = 10**(-0.4 * (B_mag - magB))
        S_array.append(S)
        flux_phot = flux_slitloss * S
        flux_binned_phot = flux_binned * S
        fluxes_phot = [[a * S for a in fluxes_slitloss[b]] for b in range(len(fluxes_slitloss))]
    
        magB_scaled = -2.5 * np.log10((trapezoid(flux_binned_phot * transmit_f[0])/trapezoid(transmit_f[0])) / 632.5e-11)
        magV_scaled = -2.5 * np.log10((trapezoid(flux_binned_phot * transmit_f[1])/trapezoid(transmit_f[1])) / 363.1e-11)
        magR_scaled = -2.5 * np.log10((trapezoid(flux_binned_phot * transmit_f[2])/trapezoid(transmit_f[2])) / 217.7e-11)
        print('Scaled by B:')
        print(f'Bmag: {magB_scaled}')
        print(f'Vmag: {magV_scaled}')
        print(f'Rmag: {magR_scaled}')
    
        wave_planck = np.linspace(10,2500,1000)
    
        maxi = 1.2 * np.max(fluxes_phot[0])
    
        fig, ax1 = plt.subplots(figsize=(10,5))
        ax2 = ax1.twinx()
        colours1 = ['red', 'blue', 'green']
        for i in range(3):
            ax1.plot(waves[i],fluxes[i],linewidth = 0.15, alpha = 0.3, color = colours1[i])
            ax1.plot(waves[i],fluxes_slitloss[i],linewidth = 0.2, alpha = 0.6, color = colours1[i])
            ax1.plot(waves[i],fluxes_phot[i],linewidth = 0.25, alpha = 1, color = colours1[i])
            #ax2.plot(wave_f, transmit_f[i], lw = 0.5, color = colours[i], label = names[i])
        temp = star['Teff']
        dist = star['Dist']
        #ax1.plot(wave_planck,planck_law(wave_planck, temp, dist), c ='magenta', lw = '0.4', label = 'Blackbody Curve')
        ax1.set_ylim(0, maxi)
        ax2.set_ylim(0, 1.2)
        ax1.set_xlim(o, 900)
        ax1.set_xlabel(r'Wavelength (nm)')
        ax1.set_ylabel(r'Flux ($erg\ cm^{-2} s^{-1} \AA^{-1}$)')
        ax2.set_ylabel(r'Filter Transmission')
        ax1.legend(loc = 'upper right')
        ax2.legend()
        ax1.set_title(f'{SpType} type star {name}')
    
        path = Path("GitHub/StellarAtmosphereModelling/figures")
        SpType_firstletter = SpType[0]
        
        
        plt.savefig(path / f"Type_{SpType_firstletter}/{name}_corrections.png", bbox_inches = 'tight')
        
        
    """
    count += 1
    if count > 10:
        sys.exit()
    """
plt.show()

print(f'Before Slitloss: {np.mean(before)} +- {np.std(before)}')
print(f'After Slitloss: {np.mean(after)} +- {np.std(after)}')

plt.figure(figsize = (9,5))
plt.hist(S_array, bins = 100)
