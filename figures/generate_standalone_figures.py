"""Standalone views of archived data; not new simulations or original MATLAB exports."""
from pathlib import Path
import numpy as np
from scipy.io import loadmat
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]; DATA=ROOT/'03_Numerical_Data'; OUT=ROOT/'04_Results_and_Figures'/'Standalone_from_archived_data'
if not DATA.exists(): DATA=ROOT/'data'; OUT=ROOT/'figures'/'Standalone_from_archived_data'
OUT.mkdir(parents=True,exist_ok=True)
m=loadmat(DATA/'reentry_case_data.mat',simplify_cells=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'figure.facecolor':'white','axes.facecolor':'white','axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
def save(name,fig):
    fig.tight_layout(); fig.savefig(OUT/(name+'.png'),dpi=300,bbox_inches='tight'); fig.savefig(OUT/(name+'.pdf'),bbox_inches='tight'); plt.close(fig)
for name,y,label,color in [('reference_heat_flux',m['qtrue'],'Prescribed synthetic flux','#20252a'),('reconstructed_heat_flux_J4',m['qhat'],'Fourier reconstruction, J = 4','#1766a5'),('signed_flux_error_J4',m['qhat']-m['qtrue'],'Reconstructed minus reference','#b33b34')]:
    fig,ax=plt.subplots(figsize=(7.5,4)); ax.plot(m['mid'],y/1000,color=color,lw=1.6,label=label); ax.set(xlabel='Time (s)',ylabel='Flux error (kW/m²)' if name.startswith('signed') else 'Net inward heat flux (kW/m²)',xlim=(0,1800)); ax.grid(alpha=.2); ax.legend(frameon=False); save(name,fig)
lo=min(m['Tfield'].min(),m['TfieldHat'].min()); hi=max(m['Tfield'].max(),m['TfieldHat'].max()); levels=np.linspace(lo,hi,33)
for name,key in [('reference_temperature_field','Tfield'),('reconstructed_temperature_field_J4','TfieldHat')]:
    fig,ax=plt.subplots(figsize=(7.5,4)); c=ax.contourf(m['edges'],m['x']*1000,m[key],levels=levels,cmap='viridis'); ax.set(xlabel='Time (s)',ylabel='Depth from heated face (mm)'); fig.colorbar(c,ax=ax,label='Temperature (K)'); ax.axhline(m['P']['xs']*1000,color='white',ls='--',lw=1); save(name,fig)
