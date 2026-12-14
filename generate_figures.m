%% IHCP: publication figures and independent baseline check
% S Sivasree | M.Tech Thermal Science | NIT Calicut
% MATLAB R2020a or newer; Base MATLAB only. Run from extracted folder.
% Recomputes A, QR baseline, SVD and minimum-norm inversion from archived data.
% Monte Carlo, Tikhonov, ramp, FV and sensitivity plots use archived Python
% study CSVs; this is a MATLAB plotting workflow, not a rerun of those studies.
clear; close all; clc;
root=fileparts(mfilename('fullpath'));
out=fullfile(root,'matlab_figures'); if ~exist(out,'dir'), mkdir(out); end
D=load(fullfile(root,'data','reentry_case_data.mat')); P=D.P;
t=D.t(:); mid=D.mid(:); edges=D.edges(:); q=D.qtrue(:);
d=D.Tobs(:)-P.T0; clean=D.Tclean(:)-P.T0;
R=readtable(fullfile(root,'results','reconstructions.csv'));
MC=readtable(fullfile(root,'results','monte_carlo.csv'));
TR=readtable(fullfile(root,'results','tikhonov_sweep.csv'));
TZ=readtable(fullfile(root,'results','tikhonov_zero_sweep.csv'));
FV=readtable(fullfile(root,'results','fv_comparison.csv'));
F=readtable(fullfile(root,'results','independent_forward.csv'));
SD=readtable(fullfile(root,'results','sensor_depth.csv'));
MM=readtable(fullfile(root,'results','model_mismatch.csv'));
old=readtable(fullfile(root,'data','basis_metrics.csv'));
S=jsondecode(fileread(fullfile(root,'results','summary.json')));
assert(max(abs(R.time_s-mid))<1e-9 && max(abs(R.true_flux_W_m2-q))<1e-6,'Data mismatch');
% Consistent white-background academic figures, independent of MATLAB theme.
set(groot,'defaultFigureColor','w','defaultAxesColor','w', ...
 'defaultAxesXColor','k','defaultAxesYColor','k','defaultAxesZColor','k', ...
 'defaultTextColor','k','defaultAxesFontName','Times New Roman', ...
 'defaultAxesFontSize',12,'defaultAxesLineWidth',0.8, ...
 'defaultLineLineWidth',1.5,'defaultLegendColor','w','defaultLegendTextColor','k', ...
 'defaultAxesGridColor',[.3 .3 .3],'defaultAxesGridAlpha',.15);
c1=[0 0 0]; c2=[0 .35 .70]; c3=[.75 .16 .12]; c4=[.13 .50 .32];
%% Recompute original inverse model (not merely replotting)
A=step_response(t-edges(1:end-1)',P.xs,P)-step_response(t-edges(2:end)',P.xs,P);
[U,W,V]=svd(A,'econ'); s=diag(W); m=numel(t);
V=V(:,1:numel(s)); U=U(:,1:numel(s)); keep=s>max(size(A))*eps(s(1));
qmin=V(:,keep)*((U(:,keep)'*d)./s(keep));
qmin0=V(:,keep)*((U(:,keep)'*clean)./s(keep));
J=old.J; E=zeros(size(J)); RM=E; Qhat=zeros(numel(mid),numel(J));
for j=1:numel(J)
    Phi=ones(numel(mid),2*J(j)+1);
    for h=1:J(j)
        Phi(:,2*h)=cos(2*pi*h*mid/P.tf); Phi(:,2*h+1)=sin(2*pi*h*mid/P.tf);
    end
    [Q,B]=qr(A*Phi,0); coeff=B\(Q'*d); Qhat(:,j)=Phi*coeff;
    E(j)=100*norm(Qhat(:,j)-q)/norm(q); RM(j)=norm(A*Qhat(:,j)-d)/sqrt(m);
end
q4=Qhat(:,J==4); q8=Qhat(:,J==8); fit=P.T0+A*q4;
assert(max(abs(E-old.FluxError_percent))<1e-6,'Baseline flux errors do not match archive');
assert(max(abs(RM-old.TemperatureRMSE_K))<1e-6,'Baseline temperature errors do not match archive');
assert(max(abs(qmin-R.minnorm_noisy))<1e-3,'Minimum norm mismatch');
writetable(table(J,RM,E,'VariableNames',{'J','TemperatureRMSE_K','FluxError_percent'}),fullfile(out,'matlab_baseline_check.csv'));
writetable(table((1:numel(s))',s,s/s(1),abs(U'*d),'VariableNames',{'index','sigma','normalized_sigma','abs_uTd'}),fullfile(out,'matlab_singular_values.csv'));
fprintf('Baseline verification passed. Minimum-norm error: %.6f %% (clean %.6f %%)\n',100*norm(qmin-q)/norm(q),100*norm(qmin0-q)/norm(q));
%% 01 Original flux reconstruction and residual
f=fig(850,650); tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
nexttile; plot(mid,q/1000,'-','Color',c1); hold on; plot(mid,q4/1000,'--','Color',c2); ylabel('Net inward flux (kW/m^2)'); legend('Prescribed pulse','Fourier J = 4','Location','best'); title('Surface heat-flux reconstruction'); grid on;
nexttile; plot(mid,(q4-q)/1000,'Color',c3); yline(0,':k'); xlabel('Time (s)'); ylabel('Flux error (kW/m^2)'); grid on; savefigs(f,out,'01_flux_reconstruction');
%% 02 Sensor history and residual
f=fig(850,650); tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
nexttile; plot(t,D.Tobs,'.','Color',[.55 .55 .55],'MarkerSize',5); hold on; plot(t,D.Tclean,'Color',c1); plot(t,fit,'--','Color',c2); ylabel('Temperature (K)'); legend('Synthetic observations','Noise-free reference','Fourier J = 4','Location','best'); title('Temperature at 8 mm depth'); grid on;
nexttile; plot(t,D.Tobs(:)-fit,'Color',c2); hold on; yline(P.sigmaT,'--','Color',c3); yline(-P.sigmaT,'--','Color',c3); xlabel('Time (s)'); ylabel('Residual (K)'); grid on; savefigs(f,out,'02_sensor_temperature');
%% 03–04 Contours: archived MATLAB temperature fields
f=fig(1050,460); tiledlayout(1,2,'TileSpacing','compact','Padding','compact'); lim=[min(D.Tfield(:)) max([D.Tfield(:); D.TfieldHat(:)])];
nexttile; contourf(edges,D.x(:)*1000,D.Tfield,24,'LineColor','none'); caxis(lim); colorbar; xlabel('Time (s)'); ylabel('Depth (mm)'); title('Synthetic reference (K)');
nexttile; contourf(edges,D.x(:)*1000,D.TfieldHat,24,'LineColor','none'); caxis(lim); colorbar; xlabel('Time (s)'); ylabel('Depth (mm)'); title('Reconstructed field (K)'); colormap(f,parula(256)); savefigs(f,out,'03_depth_time_contours');
f=fig(850,480); contourf(edges,D.x(:)*1000,abs(D.TfieldHat-D.Tfield),24,'LineColor','none'); colormap(f,parula(256)); cb=colorbar; cb.Label.String='Absolute error (K)'; xlabel('Time (s)'); ylabel('Depth (mm)'); title('Temperature field error, J = 4'); savefigs(f,out,'04_temperature_error');
%% 05 Basis comparison
f=fig(1000,420); tiledlayout(1,2,'TileSpacing','compact','Padding','compact'); nexttile; plot(J,RM,'o-','Color',c2); xlabel('Fourier harmonics J'); ylabel('Temperature RMSE (K)'); grid on; nexttile; plot(J,E,'s-','Color',c2); xlabel('Fourier harmonics J'); ylabel('Relative flux error (%)'); grid on; savefigs(f,out,'05_basis_comparison');
%% 06 Unrestricted inversion vs Fourier
f=fig(850,480); plot(mid,qmin/1000,'Color',c3,'LineWidth',.75); hold on; plot(mid,q/1000,'Color',c1,'LineWidth',2); plot(mid,q8/1000,'--','Color',c2,'LineWidth',1.6); xlabel('Time (s)'); ylabel('Net inward flux (kW/m^2)'); legend('Minimum norm','Prescribed pulse','Fourier J = 8','Location','best'); grid on; savefigs(f,out,'inversion');
%% 07 Singular values
f=fig(850,460); semilogy(1:numel(s),s/s(1),'Color',c2); xlabel('Singular value index'); ylabel('Normalized singular value'); grid on; savefigs(f,out,'spectrum');
%% 08 Picard coefficients
f=fig(850,460); semilogy(1:numel(s),max(abs(U'*d),realmin),'Color',c2,'LineWidth',.8); hold on; semilogy(1:numel(s),max(abs(U'*clean),realmin),'Color',c1,'LineWidth',.8); yline(P.sigmaT,'--','Color',c3); xlabel('Singular vector index'); ylabel('Coefficient magnitude (K)'); legend('Noisy data','Noise-free data','Noise SD','Location','best'); grid on; savefigs(f,out,'picard_coefficients');
%% 09 Monte Carlo: archived 200-trial study, empirical percentile bands
f=fig(850,500); hold on; levels=unique(MC.noise_SD_K); chosen=levels([1 2 4 5]); colors=[c1;c2;c3;c4];
for j=1:numel(chosen)
    a=sortrows(MC(MC.noise_SD_K==chosen(j),:),'J');
    fill([a.J;flipud(a.J)],[a.p2_5;flipud(a.p97_5)],colors(j,:),'FaceAlpha',.12,'EdgeColor','none','HandleVisibility','off');
    plot(a.J,a.mean_error_pct,'o-','Color',colors(j,:),'DisplayName',sprintf('%.3g K SD',chosen(j)),'MarkerSize',4);
end
set(gca,'YScale','log'); xlabel('Fourier harmonics J'); ylabel('Relative flux error (%)'); legend('Location','best'); grid on; savefigs(f,out,'monte_carlo');
%% 10 Regularization: archived second-difference Tikhonov
f=fig(850,460); plot(mid,q/1000,'Color',c1,'LineWidth',2); hold on; plot(mid,q8/1000,'--','Color',c2); plot(mid,R.tikhonov/1000,':','Color',c3,'LineWidth',2); xlabel('Time (s)'); ylabel('Net inward flux (kW/m^2)'); legend('Prescribed pulse','Fourier J = 8','Tikhonov D_2','Location','best'); grid on; savefigs(f,out,'regularized');
%% 11 L-curve and parameter sensitivity
[~,ix]=min(abs(TR.lambda-S.tikhonov_lambda));
f=fig(850,460); loglog(TR.scaled_residual_norm,TR.scaled_roughness_norm,'o-','Color',c2,'MarkerSize',4); hold on; loglog(TR.scaled_residual_norm(ix),TR.scaled_roughness_norm(ix),'s','Color',c3,'MarkerFaceColor',c3,'MarkerSize',8); xlabel('Scaled residual norm'); ylabel('Second-difference norm'); legend('Parameter sweep','Discrepancy selection','Location','best'); grid on; savefigs(f,out,'lcurve');
f=fig(850,460); loglog(TR.lambda,TR.flux_error_pct,'o-','Color',c2,'MarkerSize',4); hold on; loglog(TZ.lambda,TZ.flux_error_pct,'--','Color',c3); xline(S.tikhonov_lambda,':','Color',c2,'HandleVisibility','off'); xline(S.tikhonov_zero_lambda,':','Color',c3,'HandleVisibility','off'); xlabel('Regularization parameter (scaled)'); ylabel('Relative flux error (%)'); legend('Second difference','Zeroth order','Location','best'); grid on; savefigs(f,out,'regularization_sensitivity');
%% 12 Independent FV comparison (archived numerical results)
f=fig(850,460); plot(F.time_s,F.green_K,'Color',c1,'LineWidth',2); hold on; plot(F.time_s,F.fv_K,'--','Color',c2); plot(t(1:5:end),D.Tobs(1:5:end),'.','Color',[.55 .55 .55]); xline(P.tf/3,':','Color',c3,'HandleVisibility','off'); [~,pk]=max(D.Tclean); xline(t(pk),':','Color',c4,'HandleVisibility','off'); xlabel('Time (s)'); ylabel('Temperature at 8 mm (K)'); legend('Green function','Independent FV','Synthetic observations (subset)','Location','best'); grid on; savefigs(f,out,'sensor');
f=fig(850,460); loglog(FV.cells,FV.max_difference_vs_baseline_K,'o-','Color',c2); hold on; loglog(FV.cells,FV.rmse_vs_baseline_K,'s--','Color',c3); xlabel('Number of control volumes'); ylabel('Temperature discrepancy (K)'); legend('Maximum difference','RMSE','Location','best'); title('Joint spatial and temporal refinement'); grid on; savefigs(f,out,'fv_convergence');
%% 13 Reference field for LinkedIn
f=fig(850,460); contourf(edges,D.x(:)*1000,D.Tfield,32,'LineColor','none'); colormap(f,parula(256)); cb=colorbar; cb.Label.String='Temperature (K)'; hold on; yline(P.xs*1000,'--w','Sensor','LineWidth',1.2); xlabel('Time (s)'); ylabel('Depth from hot face (mm)'); savefigs(f,out,'thermal_field');
%% 14 Nonperiodic ramp (archived matched-model stress test)
f=fig(850,460); plot(mid,R.ramp_true/1000,'Color',c1,'LineWidth',2); hold on; plot(mid,R.ramp_fourier/1000,'--','Color',c2); plot(mid,R.ramp_tikhonov/1000,':','Color',c3,'LineWidth',2); xlabel('Time (s)'); ylabel('Net inward flux (kW/m^2)'); legend('Equal-energy ramp','Fourier J = 8','Tikhonov D_2','Location','best'); grid on; savefigs(f,out,'ramp');
%% 15 Sensor sensitivity and model mismatch
f=fig(850,460); errorbar(SD.depth_mm,SD.mean_error_pct,SD.sd_error_pct,'o-','Color',c2,'CapSize',6); xlabel('Sensor depth (mm)'); ylabel('Mean relative flux error (%)'); title('Sensor depth sensitivity (mean +/- 1 SD)'); grid on; savefigs(f,out,'sensor_depth');
f=fig(1000,420); tiledlayout(1,2,'TileSpacing','compact','Padding','compact'); a=MM(strcmp(string(MM.parameter),'sensor_depth_mm'),:); b=MM(strcmp(string(MM.parameter),'conductivity_W_mK'),:); nexttile; plot(a.assumed_value,a.clean_flux_error_pct,'o-','Color',c2); xlabel('Assumed depth (mm)'); ylabel('Relative flux error (%)'); grid on; nexttile; plot(b.assumed_value,b.clean_flux_error_pct,'s-','Color',c3); xlabel('Assumed conductivity (W/(m K))'); ylabel('Relative flux error (%)'); grid on; savefigs(f,out,'model_mismatch');
fprintf('\nFinished. Upload the entire matlab_figures folder (ZIP) for report revision.\n%s\n',out);
%% Helpers
function f=fig(w,h)
f=figure('Color','w','Position',[100 100 w h],'InvertHardcopy','off');
end
function savefigs(f,out,name)
% Explicit colors prevent dark theme from affecting exports.
ax=findall(f,'Type','axes'); for j=1:numel(ax), set(ax(j),'Color','w','XColor','k','YColor','k','Box','on','TickDir','out'); end
cb=findall(f,'Type','colorbar'); for j=1:numel(cb), cb(j).Color='k'; end
lg=findall(f,'Type','legend'); for j=1:numel(lg), lg(j).TextColor='k'; lg(j).Color='w'; lg(j).EdgeColor=[.3 .3 .3]; end
drawnow; exportgraphics(f,fullfile(out,[name '.png']),'Resolution',300,'BackgroundColor','white');
exportgraphics(f,fullfile(out,[name '.pdf']),'ContentType','vector','BackgroundColor','white');
savefig(f,fullfile(out,[name '.fig'])); close(f);
end
function S=step_response(u,x,P)
[v,~,idx]=unique(max(u(:),0)); n=(1:P.Ng)'; beta=P.k/(P.rho*P.cp)*(n*pi/P.L).^2;
w=cos(n*pi*x/P.L)./beta; val=zeros(size(v));
for j=1:2048:numel(v)
    id=j:min(j+2047,numel(v)); z=v(id)'; val(id)=(z+2*w'*(-expm1(-beta*z)))'/(P.rho*P.cp*P.L);
end
S=reshape(val(idx),size(u));
end
