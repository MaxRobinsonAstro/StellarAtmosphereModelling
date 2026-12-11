import requests
import pandas as pd
from astropy.io import fits
import sys
from astropy.time import Time


df = pd.read_pickle('OneDrive - Maynooth University/Project/df_Iglesias.pkl')
count = 0
for name in df['Name']:
    
    star = df.loc[df['Name'] == name].iloc[0]
    
    f_UVB = star['UVB']
    f_VIS = star['VIS']
    f_NIR = star['NIR']
    
    if pd.isna(f_UVB) == False and pd.isna(f_VIS) == False and pd.isna(f_NIR) == False:

        with fits.open(f_UVB) as s:
            data = s[1].data
            
            print('UVB')
            date_obs = s[0].header['DATE-OBS']
            print(date_obs)
            obj = s[0].header['OBJECT']
            print(obj)
            start = Time(s[0].header['MJD-OBS'], format = 'mjd', scale = 'utc')
            start = start.fits
            print(start)
            end = Time(s[0].header['MJD-END'], format = 'mjd', scale = 'utc')
            end = end.fits
            print(end)
            print()
            st = s[0].header['HIERARCH ESO OBS START']
            print(st)
            print(s[0].header['HIERARCH ESO TPL START'])
            print(s[0].header['HIERARCH ESO OBS EXECTIME'])
            print(s[0].header['TEXPTIME'])
            print()
            airmass1 = s[0].header['HIERARCH ESO TEL AIRM START']
            print(airmass1)
            airmass2 = s[0].header['HIERARCH ESO TEL AIRM END']
            print(airmass2)
            seeing1 = s[0].header['HIERARCH ESO TEL AMBI FWHM START']
            print(seeing1)
            seeing2 = s[0].header['HIERARCH ESO TEL AMBI FWHM END']
            print(seeing2)
            print(s[0].header['HIERARCH ESO TEL IA FWHM'])
            
            
            response = requests.get(f'https://www.eso.org/asm/api/?from={st}Z&to={end}Z&fields=dimm_paranal-fwhm')
            
            dimm = response.json()
            
        with fits.open(f_VIS) as s:
            data = s[1].data
            
            print('VIS')
            date_obs = s[0].header['DATE-OBS']
            print(date_obs)
            obj = s[0].header['OBJECT']
            print(obj)
            start = Time(s[0].header['MJD-OBS'], format = 'mjd', scale = 'utc')
            start = start.fits
            print(start)
            end = Time(s[0].header['MJD-END'], format = 'mjd', scale = 'utc')
            end = end.fits
            print(end)
            print()
            print(s[0].header['HIERARCH ESO OBS START'])
            print(s[0].header['HIERARCH ESO TPL START'])
            print(s[0].header['HIERARCH ESO OBS EXECTIME'])
            print(s[0].header['TEXPTIME'])
            print()
            airmass1 = s[0].header['HIERARCH ESO TEL AIRM START']
            #print(airmass1)
            airmass2 = s[0].header['HIERARCH ESO TEL AIRM END']
            #print(airmass2)
            seeing1 = s[0].header['HIERARCH ESO TEL AMBI FWHM START']
            #print(seeing1)
            seeing2 = s[0].header['HIERARCH ESO TEL AMBI FWHM END']
            #print(seeing2)
            #print(s[0].header['HIERARCH ESO TEL IA FWHM'])
            
        
        with fits.open(f_NIR) as s:
            data = s[1].data
            
            print('NIR')
            date_obs = s[0].header['DATE-OBS']
            print(date_obs)
            obj = s[0].header['OBJECT']
            print(obj)
            start = Time(s[0].header['MJD-OBS'], format = 'mjd', scale = 'utc')
            start = start.fits
            print(start)
            end = Time(s[0].header['MJD-END'], format = 'mjd', scale = 'utc')
            end = end.fits
            print(end)
            print()
            print(s[0].header['HIERARCH ESO OBS START'])
            print(s[0].header['HIERARCH ESO TPL START'])
            print(s[0].header['HIERARCH ESO OBS EXECTIME'])
            print(s[0].header['TEXPTIME'])
            print()
            airmass1 = s[0].header['HIERARCH ESO TEL AIRM START']
            #print(airmass1)
            airmass2 = s[0].header['HIERARCH ESO TEL AIRM END']
            #print(airmass2)
            seeing1 = s[0].header['HIERARCH ESO TEL AMBI FWHM START']
            #print(seeing1)
            seeing2 = s[0].header['HIERARCH ESO TEL AMBI FWHM END']
            #print(seeing2)
            #print(s[0].header['HIERARCH ESO TEL IA FWHM'])
            
    count += 1
    if count >= 1:
        sys.exit()
            