import sys
sys.path.append(r'GitHub/StellarAtmosphereModelling')
from xshooter_pipeline import S_array
import matplotlib.pyplot as plt

plt.style.use('default')
plt.rcParams.update({
    'text.usetex' : True,
    'font.family' : 'serif',
    'font.serif' : 'cmr10',
    'axes.formatter.use_mathtext' : True,
    'axes.unicode_minus' : False,
    'font.size' : 12 })

plt.figure(figsize = (9,5))
plt.hist(S_array, bins = 500)
plt.xlim(0,2.5)
plt.title('Histogram of scaling factor S to scale spectra to catalogue magnitudes')
plt.ylabel('Counts')
plt.xlabel('Scaling Factor S')
plt.text(2, 12, '$F_{corrected} = S\cdot F_{original}$', horizontalalignment = 'center', fontsize = 16)
plt.show()