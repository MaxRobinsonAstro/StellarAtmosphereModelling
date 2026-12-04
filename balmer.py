import numpy as np
import matplotlib.pyplot as plt
import sys
sys.path.append(r'GitHub/StellarAtmosphereModelling')
from HIP_40594 import wave_binned, flux_binned

fig, ax1 = plt.subplots(figsize=(10,6))
ax1.plot(wave_binned, flux_binned, color = 'indigo', lw = 0.8)
ax1.axvline(364.5, c = 'black', lw = 0.7, linestyle = '--')
ax1.set_xscale('log')
ax1.axis('off')
ax1.set_xlim(320, 450)
ax1.set_ylim(0.3e-11,1e-11)
plt.savefig("GitHub/StellarAtmosphereModelling/figures/balmer_jump.svg", bbox_inches = 'tight')

plt.show()