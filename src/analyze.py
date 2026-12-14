"""Reproduce baseline and run independent synthetic numerical studies. Python 3.10+."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.io import loadmat
from scipy.linalg import svd, lstsq, solve_banded
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/'results'; OUT.mkdir(exist_ok=True)
m=loadmat(ROOT/'data/reentry_case_data.mat',simplify_cells=True); P=m['P']; t=m['t'].astype(float); mid=m['mid'].astype(float); edges=m['edges'].astype(float); q=m['qtrue']; d=m['Tobs']-P['T0']; clean=m['Tclean']-P['T0']; sigma=P['sigmaT']; L=P['L']; k=P['k']; rho=P['rho']; cp=P['cp']; alpha=k/(rho*cp); tf=P['tf']; M=len(t); N=len(mid)
def step(u,x,ng=200):
    v,idx=np.unique(np.maximum(u,0),return_inverse=True); n=np.arange(1,ng+1); beta=alpha*(n*np.pi/L)**2
    s=(v+2*(np.cos(n*np.pi*x/L)/beta)@(-np.expm1(-beta[:,None]*v[None,:])))/(rho*cp*L)
    return s[idx].reshape(u.shape)
def response(x,ng=200): return step(t[:,None]-edges[:-1],x,ng)-step(t[:,None]-edges[1:],x,ng)
def phi(J):
    w=2*np.pi*mid/tf; return np.column_stack([np.ones(N)]+[v for j in range(1,J+1) for v in (np.cos(j*w),np.sin(j*w))])
def err(x,truth=q): return 100*np.linalg.norm(x-truth,axis=0)/np.linalg.norm(truth,axis=0)
A=response(P['xs']); U,s,Vh=svd(A,full_matrices=False); pinv=(Vh.T/s)@U.T
base=[]; fits={}; originals=pd.read_csv(ROOT/'data/basis_metrics.csv')
for J in originals.J:
    F=phi(J); B=A@F; Q,R=np.linalg.qr(B); c=np.linalg.solve(R,Q.T@d); h=F@c; fits[int(J)]=h; base.append([J,np.linalg.norm(B@c-d)/np.sqrt(M),err(h)])
base=pd.DataFrame(base,columns=['J','rmse_K','flux_error_pct']); base.to_csv(OUT/'baseline_reproduction.csv',index=False)
assert np.max(np.abs(base.flux_error_pct-originals.FluxError_percent))<1e-7
assert np.max(np.abs(base.rmse_K-originals.TemperatureRMSE_K))<1e-7
assert np.max(np.abs(fits[4]-m['qhat']))<1e-6
np.savetxt(OUT/'singular_values.csv',np.c_[np.arange(1,len(s)+1),s,s/s[0],np.abs(U.T@d)],delimiter=',',header='index,sigma,normalized_sigma,abs_uTd',comments='')
# Paired Monte Carlo draws; percentage noise defined relative to peak clean temperature rise.
rng=np.random.default_rng(20261213); Z=rng.standard_normal((M,200)); Jlist=[1,2,3,4,6,8,10,12,16,20,30]; levels=[0,.25,.001*max(clean),.005*max(clean),.01*max(clean),.02*max(clean),.05*max(clean)]; rows=[]
for J in Jlist:
    F=phi(J); B=A@F; Q,R=np.linalg.qr(B); H=F@np.linalg.solve(R,Q.T); q0=H@clean
    for noise in levels:
        hs=q0[:,None]+noise*(H@Z); es=err(hs,q[:,None]); rows.append([J,noise,es.mean(),es.std(ddof=1),*np.percentile(es,[2.5,97.5]),err(q0),np.sqrt(np.mean(np.sum((hs-q0[:,None])**2,axis=0)))/np.linalg.norm(q)*100])
mc=pd.DataFrame(rows,columns=['J','noise_SD_K','mean_error_pct','sd_error_pct','p2_5','p97_5','clean_bias_pct','noise_rms_pct']); mc.to_csv(OUT/'monte_carlo.csv',index=False)
# Tikhonov in scaled coordinates z=q/qpeak, y=d/(max clean rise).
# Dimensionless roughness penalty D2 uses unscaled second differences on uniform bins.
scale=P['qpeak']; ts=max(clean); As=A*scale/ts; y=d/ts; D=np.diff(np.eye(N),n=2,axis=0); lambdas=np.logspace(-5,3,25); target=sigma*np.sqrt(M)/ts
# QR-based augmented least squares; no normal equations.
reg=[]; regfits=[]
for lam in lambdas:
    z=lstsq(np.vstack([As,lam*D]),np.r_[y,np.zeros(N-2)],lapack_driver='gelsy')[0]; h=z*scale; r=np.linalg.norm(As@z-y); rough=np.linalg.norm(D@z); reg.append([lam,r,rough,err(h)]); regfits.append(h)
reg=pd.DataFrame(reg,columns=['lambda','scaled_residual_norm','scaled_roughness_norm','flux_error_pct']); idx=int(np.argmin(abs(reg.scaled_residual_norm-target))); lam=float(lambdas[idx]); hreg=regfits[idx]; reg.to_csv(OUT/'tikhonov_sweep.csv',index=False)
# Independent cell-centered finite volume, Crank-Nicolson, insulated rear, prescribed face flux.
def pulse(tm):
    u=tm/tf; return scale*(729/16)*u*u*(1-u)**4
def fv(n,dt):
    dx=L/n; r=alpha*dt/dx**2; diag=np.full(n,1+r); diag[[0,-1]]=1+r/2
    ab=np.zeros((3,n)); ab[1]=diag; ab[0,1:]=-r/2; ab[2,:-1]=-r/2
    a=np.zeros(n); obs=[]; x=(np.arange(n)+.5)*dx; stride=round(P['dtObs']/dt)
    for i in range(round(tf/dt)):
        rhs=a.copy(); diff=np.diff(a); rhs[:-1]+=r/2*diff; rhs[1:]-=r/2*diff
        rhs[0]+=dt*(pulse(i*dt)+pulse((i+1)*dt))/(2*rho*cp*dx); a=solve_banded((1,1),ab,rhs,check_finite=False)
        if (i+1)%stride==0: obs.append(np.interp(P['xs'],x,a))
    return np.array(obs),a.mean()
fvrows=[]; fvcurve=None
for n,dt in [(100,1),(200,.5),(400,.25),(800,.125)]:
    f,mean=fv(n,dt); fvrows.append([n,dt,np.max(abs(f-clean)),np.sqrt(np.mean((f-clean)**2)),mean]); fvcurve=f
pd.DataFrame(fvrows,columns=['cells','dt_s','max_difference_vs_baseline_K','rmse_vs_baseline_K','final_mean_rise_K']).to_csv(OUT/'fv_comparison.csv',index=False)
# Independent forward data inversion, with the exact archived noise vector.
F=phi(8); hfv=F@lstsq(A@F,fvcurve+(d-clean))[0]
np.savetxt(OUT/'independent_forward.csv',np.c_[t,clean+P['T0'],fvcurve+P['T0']],delimiter=',',header='time_s,green_K,fv_K',comments='')
# Zeroth-order Tikhonov, same scaling, discrepancy selected on its own grid.
s0=s*scale/ts; coeff=U.T@y; z0list=[]; zero_rows=[]
for l0 in np.logspace(-7,1,81):
    z0=Vh.T@((s0/(s0*s0+l0*l0))*coeff); r0=np.linalg.norm(As@z0-y); zero_rows.append([l0,r0,np.linalg.norm(z0),err(scale*z0)]); z0list.append(z0)
zero=pd.DataFrame(zero_rows,columns=['lambda','scaled_residual_norm','scaled_solution_norm','flux_error_pct']); iz=int(np.argmin(abs(zero.scaled_residual_norm-target))); zero.to_csv(OUT/'tikhonov_zero_sweep.csv',index=False); hzero=scale*z0list[iz]
# Nonperiodic ramp, equal integrated midpoint energy; independent noise realization reused from original.
ramp=.15+.85*mid/tf; ramp*=q.sum()/ramp.sum(); dr=A@ramp+(d-clean); F=phi(8); qramp=F@lstsq(A@F,dr)[0]; zr=lstsq(np.vstack([As,lam*D]),np.r_[dr/ts,np.zeros(N-2)],lapack_driver='gelsy')[0]; rramp=zr*scale
# The ramp comparison deliberately uses matched A (basis stress test, not independent validation).
rows=[]
for x in [.002,.004,.008,.012,.016,.024,.030]:
    ax=response(x); sx=svd(ax,compute_uv=False); F=phi(8); H=F@np.linalg.pinv(ax@F); hs=H@(ax@q[:,None]+sigma*Z); e=err(hs,q[:,None]); rows.append([x*1000,sx[0]/sx[-1],e.mean(),e.std(ddof=1)])
pd.DataFrame(rows,columns=['depth_mm','condition_nonzero_spectrum','mean_error_pct','sd_error_pct']).to_csv(OUT/'sensor_depth.csv',index=False)
# Model mismatch: true data held fixed; inverse uses wrong sensor depth or conductivity.
# Perturb conductivity consistently in both alpha and the Green coefficients.
mis=[]
for depth in [P['xs']-.0005,P['xs'],P['xs']+.0005]:
    am=response(depth); F=phi(8); hh=F@lstsq(am@F,clean)[0]; mis.append(['sensor_depth_mm',depth*1000,err(hh)])
alpha_ref=alpha
for factor in [.95,1,1.05]:
    alpha=alpha_ref*factor; am=response(P['xs']); hh=F@lstsq(am@F,clean)[0]; mis.append(['conductivity_W_mK',k*factor,err(hh)])
alpha=alpha_ref
pd.DataFrame(mis,columns=['parameter','assumed_value','clean_flux_error_pct']).to_csv(OUT/'model_mismatch.csv',index=False)
# Fixed plot style for portfolio; colors intentionally encode truth / instability / recovery.
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':'#24364b','text.color':'#152c42','xtick.color':'#33475b','ytick.color':'#33475b','axes.edgecolor':'#9ba9b6','figure.facecolor':'white','axes.facecolor':'white','grid.color':'#dce4ea','grid.alpha':.8,'savefig.dpi':180})
NAVY='#183b56'; TEAL='#087e83'; RED='#c45046'; GOLD='#d39b32'
def save(name): plt.tight_layout(); plt.savefig(OUT/(name+'.png'),bbox_inches='tight',pad_inches=.16); plt.close()
def panel(): return plt.subplots(figsize=(9,4.4))
fig,ax=panel(); ax.plot(mid,q/1000,color=NAVY,lw=2.5,label='Prescribed pulse'); ax.plot(mid,(pinv@d)/1000,color=RED,lw=.7,label='Minimum-norm inversion'); ax.plot(mid,fits[8]/1000,color=TEAL,lw=2,label='Fourier, J=8'); ax.set(xlabel='Time (s)',ylabel='Net inward heat flux (kW/m²)'); ax.grid(); ax.legend(frameon=False,loc='upper right'); save('inversion')
fig,ax=panel(); ax.plot(mid,q/1000,color=NAVY,lw=2.5,label='Prescribed pulse'); ax.plot(mid,fits[8]/1000,'--',color=TEAL,lw=1.8,label='Fourier, J=8'); ax.plot(mid,hreg/1000,color=GOLD,lw=1.6,label='Second-difference Tikhonov'); ax.set(xlabel='Time (s)',ylabel='Net inward heat flux (kW/m²)'); ax.grid(); ax.legend(frameon=False); save('regularized')
fig,ax=panel(); ax.semilogy(np.arange(1,M+1),s/s[0],color=TEAL,lw=2.5); ax.set(xlabel='Singular value index',ylabel='Normalized singular value'); ax.grid(which='both'); save('spectrum')
fig,ax=panel();
for noise,col in [(0,NAVY),(.25,TEAL),(levels[3],RED),(levels[4],GOLD)]:
    a=mc[mc.noise_SD_K==noise]; ax.plot(a.J,a.mean_error_pct,'o-',color=col,label=f'{noise:.3g} K SD'); ax.fill_between(a.J.to_numpy(),a.p2_5.to_numpy(),a.p97_5.to_numpy(),color=col,alpha=.12)
ax.set_yscale('log'); ax.set(xlabel='Fourier harmonics J',ylabel='Relative flux error (%)'); ax.grid(which='both'); ax.legend(frameon=False); save('monte_carlo')
fig,ax=panel(); ax.loglog(reg.scaled_residual_norm,reg.scaled_roughness_norm,'o-',color=TEAL,ms=4); ax.scatter(reg.scaled_residual_norm.iloc[idx],reg.scaled_roughness_norm.iloc[idx],color=RED,s=70,zorder=4,label='Nearest discrepancy target'); ax.set(xlabel='Scaled residual norm',ylabel='Second-difference norm'); ax.grid(which='both'); ax.legend(frameon=False); save('lcurve')
fig,ax=panel(); ax.plot(t,m['Tclean'],color=NAVY,lw=2.5,label='Green function baseline'); ax.plot(t,fvcurve+P['T0'],'--',color=TEAL,lw=1.8,label='Independent FV (800 cells)'); ax.scatter(t[::5],m['Tobs'][::5],s=8,color=GOLD,label='Synthetic samples (every 5th)'); ax.axvline(600,color=RED,ls=':',label='Flux peak: 600 s'); ax.axvline(t[np.argmax(clean)],color=TEAL,ls=':'); ax.set(xlabel='Time (s)',ylabel='Temperature at 8 mm (K)'); ax.grid(); ax.legend(frameon=False,fontsize=9); save('sensor')
fig,ax=panel(); im=ax.pcolormesh(m['edges'],m['x']*1000,m['Tfield'],shading='auto',cmap='inferno'); ax.axhline(8,color='white',ls='--',lw=1); ax.set(xlabel='Time (s)',ylabel='Depth from hot face (mm)'); fig.colorbar(im,ax=ax,label='Temperature (K)'); save('thermal_field')
fig,ax=panel(); sensor=pd.read_csv(OUT/'sensor_depth.csv'); ax.errorbar(sensor.depth_mm,sensor.mean_error_pct,yerr=sensor.sd_error_pct,fmt='o-',color=TEAL,capsize=4); ax.set(xlabel='Sensor depth (mm)',ylabel='Mean relative flux error (%)'); ax.grid(); save('sensor_depth')
fig,ax=panel(); ax.semilogy(np.arange(1,M+1),np.abs(U.T@d),color=TEAL,lw=.8,label='|uᵢᵀd|'); ax.semilogy(np.arange(1,M+1),np.abs(U.T@clean),color=NAVY,lw=.8,label='Noise-free coefficients'); ax.axhline(sigma,color=RED,ls='--',label='Noise SD (0.25 K)'); ax.set(xlabel='Singular vector index',ylabel='Data coefficient magnitude (K)'); ax.grid(which='both'); ax.legend(frameon=False); save('picard_coefficients')
fig,ax=panel(); ax.plot(mid,ramp/1000,color=NAVY,lw=2.5,label='Equal-energy ramp'); ax.plot(mid,qramp/1000,color=TEAL,lw=1.8,label='Fourier, J=8'); ax.plot(mid,rramp/1000,color=GOLD,lw=1.8,label='Tikhonov (baseline lambda)'); ax.set(xlabel='Time (s)',ylabel='Net inward heat flux (kW/m²)'); ax.grid(); ax.legend(frameon=False); save('ramp')
np.savetxt(OUT/'reconstructions.csv',np.c_[mid,q,pinv@clean,pinv@d,fits[4],fits[8],hreg,ramp,qramp,rramp],delimiter=',',header='time_s,true_flux_W_m2,minnorm_clean,minnorm_noisy,fourier_J4,fourier_J8,tikhonov,ramp_true,ramp_fourier,ramp_tikhonov',comments='')
summary={'A_shape':list(A.shape),'rank':int(np.sum(s>s[0]*max(A.shape)*np.finfo(float).eps)),'condition_nonzero':float(s[0]/s[-1]),'minnorm_clean_pct':float(err(pinv@clean)),'minnorm_noisy_pct':float(err(pinv@d)),'J4_pct':float(err(fits[4])),'J8_pct':float(err(fits[8])),'J12_pct':float(err(fits[12])),'independent_FV_J8_pct':float(err(hfv)),'tikhonov_zero_lambda':float(zero['lambda'].iloc[iz]),'tikhonov_zero_pct':float(err(hzero)),'tikhonov_zero_rmse_K':float(np.linalg.norm(A@hzero-d)/np.sqrt(M)),'tikhonov_lambda':lam,'tikhonov_pct':float(err(hreg)),'tikhonov_rmse_K':float(np.linalg.norm(A@hreg-d)/np.sqrt(M)),'ramp_fourier_pct':float(err(qramp,ramp)),'ramp_tikhonov_pct':float(err(rramp,ramp)),'fv_max_diff_K':float(fvrows[-1][2]),'fv_rmse_K':float(fvrows[-1][3]),'peak_sensor_K':float(max(m['Tclean'])),'peak_sensor_s':float(t[np.argmax(clean)]),'peak_surface_K':float(m['Tfield'][0].max()),'energy_J_m2':float(scale*tf*(729/16)/105),'noise_SD_sample_K':float(np.std(d-clean,ddof=1)),'temperature_field_max_difference_K':float(np.max(np.abs(m['Tfield']-m['TfieldHat'])))}
# Integral of u^2(1-u)^4 = Beta(3,5)=1/105.
(OUT/'summary.json').write_text(json.dumps(summary,indent=2)); print(json.dumps(summary,indent=2))
