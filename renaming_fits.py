import sys
sys.path.append(r'GitHub/StellarAtmosphereModelling')
from pathlib import Path
from astropy.io import fits

folder = Path(r'C:\Users\mrobinson\GitHub\StellarAtmosphereModelling\Fits')

best_snr = {}

for file in folder.iterdir():
    
    with fits.open(file) as s:
        
        date_obs = s[0].header['DATE-OBS']
        obj = s[0].header['OBJECT']
        arm = s[0].header['HIERARCH ESO SEQ ARM']
        snr = s[0].header['SNR']
    
    if (obj, arm) not in best_snr or snr > best_snr[(obj, arm)][0]:
        best_snr[(obj, arm)] = (snr, file)    
   
        
for (obj, arm), (snr, file) in best_snr.items():
    
    path_prefix = Path(r'C:\Users\mrobinson\GitHub\StellarAtmosphereModelling\Fits')
    path = path_prefix / f'{obj}_{arm}.fits'
    
    if file != path:
        file.rename(path)
 