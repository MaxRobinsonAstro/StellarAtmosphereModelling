import requests
import pandas as pd
from astropy.io import fits
import sys
from astropy.time import Time, TimeDelta
import numpy as np

df = pd.read_pickle('OneDrive - Maynooth University/Project/df_Iglesias.pkl')

column_names = ['DIMM_UVB', 'DIMM_VIS', 'DIMM_NIR']
df[column_names] = None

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
            obj = s[0].header['OBJECT']
            print(obj)
            st = Time(s[0].header['HIERARCH ESO OBS START'], format = 'fits', scale = 'utc') - TimeDelta(30, format = 'sec')
            st = st.fits
            print(st)
            en = Time(s[0].header['MJD-END'], format = 'mjd', scale = 'utc') + TimeDelta(30, format = 'sec')
            en = en.fits
            print(en)
            
            
            response = requests.get(f'https://www.eso.org/asm/api/?from={st}Z&to={en}Z&fields=dimm_paranal-fwhm')
            
            dimm = response.json()
            
            if len(dimm.get('dimm_paranal-fwhm')) != 0:
                total = 0
                for i in range(len(dimm.get('dimm_paranal-fwhm'))):
                    total += dimm.get('dimm_paranal-fwhm')[i][1]
                    print(dimm.get('dimm_paranal-fwhm')[i][1])
                dimm_avg = total / len(dimm.get('dimm_paranal-fwhm'))
                print()
                print(dimm_avg)
                print()
                
                df.loc[df['Name'] == name, 'DIMM_UVB'] = dimm_avg
                
            
        with fits.open(f_VIS) as s:
            data = s[1].data
            
            print('VIS')
            obj = s[0].header['OBJECT']
            print(obj)
            st = Time(s[0].header['HIERARCH ESO OBS START'], format = 'fits', scale = 'utc') - TimeDelta(30, format = 'sec')
            st = st.fits
            print(st)
            en = Time(s[0].header['MJD-END'], format = 'mjd', scale = 'utc') + TimeDelta(30, format = 'sec')
            en = en.fits
            print(en)
            
            response = requests.get(f'https://www.eso.org/asm/api/?from={st}Z&to={en}Z&fields=dimm_paranal-fwhm')
            
            dimm = response.json()
            
            if len(dimm.get('dimm_paranal-fwhm')) != 0:
                total = 0
                for i in range(len(dimm.get('dimm_paranal-fwhm'))):
                    total += dimm.get('dimm_paranal-fwhm')[i][1]
                    print(dimm.get('dimm_paranal-fwhm')[i][1])
                dimm_avg = total / len(dimm.get('dimm_paranal-fwhm'))
                print()
                print(dimm_avg)
                print()
                
                df.loc[df['Name'] == name, 'DIMM_VIS'] = dimm_avg
                
        with fits.open(f_NIR) as s:
            data = s[1].data
            
            print('NIR')
            obj = s[0].header['OBJECT']
            print(obj)
            st = Time(s[0].header['HIERARCH ESO OBS START'], format = 'fits', scale = 'utc') - TimeDelta(30, format = 'sec')
            st = st.fits
            print(st)
            en = Time(s[0].header['MJD-END'], format = 'mjd', scale = 'utc') + TimeDelta(30, format = 'sec')
            en = en.fits
            print(en)
            
            response = requests.get(f'https://www.eso.org/asm/api/?from={st}Z&to={en}Z&fields=dimm_paranal-fwhm')
            
            dimm = response.json()
            
            if len(dimm.get('dimm_paranal-fwhm')) != 0:
                total = 0
                for i in range(len(dimm.get('dimm_paranal-fwhm'))):
                    total += dimm.get('dimm_paranal-fwhm')[i][1]
                    print(dimm.get('dimm_paranal-fwhm')[i][1])
                dimm_avg = total / len(dimm.get('dimm_paranal-fwhm'))
                print()
                print(dimm_avg)
                print()
                
                df.loc[df['Name'] == name, 'DIMM_NIR'] = dimm_avg
                
    df.to_pickle('OneDrive - Maynooth University/Project/df_Iglesias.pkl')
            