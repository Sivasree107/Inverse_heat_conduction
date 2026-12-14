from pathlib import Path
import json
import numpy as np
from scipy.io import loadmat
from scipy.linalg import svd
import csv
HERE=Path(__file__).resolve().parent
DATA=HERE.parent/'03_Numerical_Data'
if not DATA.exists(): DATA=HERE.parent/'data'
m=loadmat(DATA/'reentry_case_data.mat',simplify_cells=True); p=m['P']; t=m['t'].astype(float); mid=m['mid'].astype(float); edges=m['edges'].astype(float); q=m['qtrue']; d=m['Tobs']-p['T0']; clean=m['Tclean']-p['T0']; alpha=p['k']/(p['rho']*p['cp']); L=p['L']
# Integrated modal step response evaluated at actual unequal time grids.
def step(u):
    v, idx=np.unique(np.maximum(u,0),return_inverse=True); n=np.arange(1,p['Ng']+1); b=alpha*(n*np.pi/L)**2
    vals=(v+2*(np.cos(n*np.pi*p['xs']/L)/b)@(-np.expm1(-b[:,None]*v[None,:])))/(p['rho']*p['cp']*L)
    return vals[idx].reshape(u.shape)
A=step(t[:,None]-edges[:-1])-step(t[:,None]-edges[1:]); U,s,Vh=svd(A,full_matrices=False)
error=lambda h:100*np.linalg.norm(h-q)/np.linalg.norm(q)
rmse=lambda x:float(np.sqrt(np.mean(np.asarray(x)**2)))
rows=[]; fits={}; coeff={}
for J in [1,2,3,4,6,8,12]:
    w=2*np.pi*mid/p['tf']; phi=np.column_stack([np.ones(len(mid))]+[f for h in range(1,J+1) for f in (np.cos(h*w),np.sin(h*w))]); B=A@phi; Q,R=np.linalg.qr(B); c=np.linalg.solve(R,Q.T@d); h=phi@c; fits[J]=h; coeff[J]=c
    rows.append({'J':J,'coefficients':2*J+1,'flux_error_percent':float(error(h)),'sensor_RMSE_K':rmse(B@c-d)})
base=np.genfromtxt(DATA/'basis_metrics.csv',delimiter=',',names=True)
assert np.max(np.abs([r['flux_error_percent'] for r in rows]-base['FluxError_percent']))<1e-7
assert np.max(np.abs([r['sensor_RMSE_K'] for r in rows]-base['TemperatureRMSE_K']))<1e-7
assert np.max(np.abs(fits[4]-m['qhat']))<1e-6
coeff_csv=np.genfromtxt(DATA/'fourier_coefficients.csv',delimiter=',',names=True)
assert np.max(np.abs(coeff[4]-coeff_csv['Value_W_m2']))<1e-6
flux_csv=np.genfromtxt(DATA/'heat_flux.csv',delimiter=',',names=True); temp_csv=np.genfromtxt(DATA/'sensor_temperatures.csv',delimiter=',',names=True)
for key in ['mid','qtrue','qhat']: assert np.allclose(flux_csv[key],m[key],rtol=1e-12,atol=1e-9)
for key in ['t','Tclean','Tobs','Tfit']: assert np.allclose(temp_csv[key],m[key],rtol=1e-12,atol=1e-9)
# Independent reconstruction of the archived fields with original mode counts.
def field(flux,ng):
    n=np.arange(1,ng+1); b=alpha*(n*np.pi/L)**2; e=edges; w=-np.expm1(-b[:,None]*e[None,:]); result=[]
    for x in m['x']:
        S=(e+2*(np.cos(n*np.pi*x/L)/b)@w)/(p['rho']*p['cp']*L)
        result.append(p['T0']+np.r_[0,np.convolve(flux,np.diff(S))[:len(flux)]])
    return np.array(result)
ref=field(q,p['NgFine']); hat=field(fits[4],p['Ng']); assert np.max(abs(ref-m['Tfield']))<1e-7; assert np.max(abs(hat-m['TfieldHat']))<1e-7
hclean=Vh.T@((U.T@clean)/s); hnoise=Vh.T@((U.T@d)/s)
rank=int(np.sum(s>max(A.shape)*np.spacing(s[0])))
result={'baseline':rows,'J4_csv_flux_error_percent':float(error(flux_csv['qhat'])),'J4_coefficient_count_archived':len(coeff_csv),'field_shape':list(ref.shape),'field_RMSE_K':rmse(m['TfieldHat']-m['Tfield']),'field_recomputed_RMSE_K':rmse(hat-ref),'field_max_abs_error_K':float(np.max(abs(hat-ref))),'field_reference_reproduction_max_K':float(np.max(abs(ref-m['Tfield']))),'field_reconstructed_reproduction_max_K':float(np.max(abs(hat-m['TfieldHat']))),'sensor_RMSE_noisy_K':rmse(m['Tfit']-m['Tobs']),'sensor_RMSE_clean_K':rmse(m['Tfit']-m['Tclean']),'sampled_flux_peak_s':float(mid[np.argmax(q)]),'sampled_flux_peak_W_m2':float(max(q)),'analytic_flux_peak_s':p['tf']/3,'clean_sensor_peak_s':float(t[np.argmax(m['Tclean'])]),'clean_sensor_peak_K':float(max(m['Tclean'])),'clean_sensor_final_K':float(m['Tclean'][-1]),'sampled_peak_delay_s':float(t[np.argmax(m['Tclean'])]-mid[np.argmax(q)]),'analytic_peak_delay_s':float(t[np.argmax(m['Tclean'])]-p['tf']/3),'A_shape':list(A.shape),'rank':rank,'nullity':len(mid)-rank,'nonzero_spectrum_ratio':float(s[0]/s[-1]),'minimum_norm_clean_percent':float(error(hclean)),'minimum_norm_noisy_percent':float(error(hnoise)),'noise_sample_SD_K':float(np.std(m['Tobs']-m['Tclean'],ddof=1)),'noise_population_SD_K':float(np.std(m['Tobs']-m['Tclean'])),'energy_J_m2':float(np.sum(q)*p['dtInv']),'baseline_CSV_checks':'passed','field_reconstruction_checks':'passed'}
print(json.dumps(result,indent=2))
