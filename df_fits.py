import sys
sys.path.append(r'GitHub/StellarAtmosphereModelling')
from Selection import df0
from renaming_fits import best_snr
import pandas as pd

fits = {}

for (obj, arm), (snr, file) in best_snr.items():
    
    fits.setdefault(obj, {})
    fits[obj][arm] = file
    
df = pd.DataFrame.from_dict(fits, orient = 'index')
    
df0 = df0.merge(df, how = 'left', right_index = True, left_on = 'Name')

df0['SpType'] = df0['SpType'].str.strip()
        
df0.to_pickle('OneDrive - Maynooth University/Project/df_Iglesias.pkl')
