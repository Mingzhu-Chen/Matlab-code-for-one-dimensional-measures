
clear
%% Load data
load bandnewton3.mat
load resultbandnewton3.mat
phi([1:14 29 30],:) = -phi([1:14 29 30],:);
%% Data pre-processing: Bayesian FFT
ind_chl_dat = 1:32; fres = 0.1;
tdata = tdata(:,ind_chl_dat); [Nt,Nchl] = size(tdata); tdata = detrend(tdata);
dt = 1/fs; tt = Nt/fs; df = 1/tt;
Fk = fft(tdata).'; Fk = Fk(:,1:fix(Nt/2)+1); Fk = sqrt(dt/Nt)*Fk(:,2:end); fk = df:df:fs/2;
%% Process data band by band
Nbnd = length(f0); band = cell(1,Nbnd); imod = 0;
for ibnd = 1:Nbnd
    Nmod_ibnd = size(S{ibnd},1); imod_ibnd = imod+1:imod+Nmod_ibnd; band{ibnd}.imod_ibnd = imod_ibnd;
    ind_f = find(fk>=f1f2(ibnd,1),1,"first"):round(fres/df):find(fk<=f1f2(ibnd,2),1,"last");
    fk_tmp = zeros(1,1,numel(fk)); fk_tmp(1,1,:) = fk;
    Fk_tmp = zeros(size(Fk,1),1,size(Fk,2)); Fk_tmp(:,1,:) = Fk;
    band{ibnd}.fk = fk_tmp(1,1,ind_f); band{ibnd}.Fk = Fk_tmp(:,1,ind_f);
    PHI_tmp = phi(ind_chl_dat,imod_ibnd); band{ibnd}.PHI = PHI_tmp./sqrt(sum(PHI_tmp.^2,1));
    imod = imod+Nmod_ibnd;
end
%% Prior distributions
Nstd = 1; Nflr = 8; b_col = 20; h_col = 0; t_col = 2; pu = 0.5;
Iz = (h_col^3)*t_col/12+(t_col^3)*b_col/12;
Iy = ((b_col^3)*t_col/12+(t_col^3)*h_col/12)*pu;
Ci = 0.313; J1 = Ci*(t_col^3)*b_col*2000;
Izmin = 0.8*Iz; Izmax = 1.3*Iz; Dist = [];
for iflr = 1:8
    Dist = cat(1,Dist,makedist("Normal","mu",0,"sigma",0.2));
end
for iflr = 1:16
    Dist = cat(1,Dist,makedist("Normal","mu",0,"sigma",0.3));
end
for iflr = 1:8
    Dist = cat(1,Dist,makedist("Normal","mu",0,"sigma",0.3));
end
Ndim = size(Dist,1);
%% Bayesian inference initialization
fem = FEM_4CSM_v2;
ind_chl_fem = [25 43 49 67 73 91 97 115 121 139 145 163 169 187 26 44 50 68 74 92 98 116 122 140 146 164 170 188 193 211 194 212];
% Keep the original likelihood function
Tfun = LKF_FFT041023(band,fem,ind_chl_fem,Dist); Tfun.Pdis = Nataf(Tfun.Dist,eye(Ndim));
Nmod_fem = 15; IntBay = SeMIS_Bay_Nataf(Tfun);
%% Experimental mode shapes
PHI_res = phi(ind_chl_dat,:); PHI_res = PHI_res./sqrt(sum(PHI_res.^2,1));
%% =========================================================
% Run 5 independent complete posterior analyses
% =========================================================
p = gcp('nocreate'); if ~isempty(p), delete(p); end
parpool('local', 90);
for irun = 1:5
    %% SeMIS
    sampler = ES(IntBay); smc = SeMCS(sampler); smc.NumSam = 10000; smc.ConPrb = 0.1; out_sm = smc.RunIte;
    %% MIS
    out_mis = MIS(out_sm);
    %% Save ONLY out_mis
    filename = sprintf('a8168good10000out_mis%d.mat',irun); save(filename,'out_mis','-v7.3'); fprintf('已保存: %s\n',filename);
    %% Posterior samples
    Z = out_mis.Z; w_mis = out_mis.Wmis;
    [u_pos,y_pos,u_all,y_all] = out_mis.PosSim;
    x_pos = Tfun.Pdis.U2X(u_pos); x_all = Tfun.Pdis.U2X(u_all);
    Lmax = max(y_all(3,:)); L_rat = -50:1:0;
    %% MAP
    Nflr = size(Dist,1); [y_map,ind_map] = max(y_pos(3,:)); x_map = x_pos(:,ind_map); k_map = x_map(1:Nflr);
    %% Posterior
    Npos = size(x_pos,2); k_pos = x_pos(1:Nflr,:);
    %% Updated frequency and mode shapes
    f_pos = zeros(Nmod_fem,Npos); PHI_pos = zeros(Nchl,Nmod_fem,Npos);
    parfor ipos = 1:Npos
        fem_tmp = FEM_4CSM_v2; fem_tmp = FEMUpt_4CSM_v02(fem_tmp,k_pos(:,ipos));
        [f_pos(:,ipos),PHI_pos_tmp] = fem_tmp.L_Slv_Mod(1:Nmod_fem);
        PHI_pos(:,:,ipos) = PHI_pos_tmp(ind_chl_fem,:);
    end
    %% Frequency statistics
    f_cov = std(f_pos,0,2)./mean(f_pos,2); f_map = f_pos(:,ind_map);
    %% MAP mode shape
    PHI_map = PHI_pos(:,:,ind_map); PHI_map = PHI_map./sqrt(sum(PHI_map.^2,1));
    %% MAC
    MAC = PHI_map.'*PHI_res;
    %% Posterior plot
    boxes = k_pos; alphaBar_normal(boxes);
    %% Mode matching
    mode_shapes1 = PHI_res; mode_shapes2 = PHI_map;
    [~,num_modes1] = size(mode_shapes1); [~,num_modes2] = size(mode_shapes2);
    best_match = zeros(num_modes1,1); max_MAC = zeros(num_modes1,1);
    frequency_diff = zeros(num_modes1,1);
    mac_value = zeros(num_modes1,num_modes2);
    for i = 1:num_modes1
        max_mac_for_mode = 0; best_mode_index = 0;
        for j = 1:num_modes2
            phi1 = mode_shapes1(:,i); phi2 = mode_shapes2(:,j);
            mac_value(i,j) = abs(phi1'*phi2)^2 / ((phi1'*phi1)*(phi2'*phi2));
            if mac_value(i,j) > max_mac_for_mode
                max_mac_for_mode = mac_value(i,j); best_mode_index = j;
            end
        end
        best_match(i) = best_mode_index; max_MAC(i) = max_mac_for_mode;
        f1 = f(i); f2 = f_map(best_mode_index); frequency_diff(i) = abs((f1-f2)/f1*100);
    end
    frequency_diff = round(frequency_diff,3);
    phi = mynormc(PHI_res);
    phi1 = phi(1:32, 9);
    phi2 = phi(1:32, 10);
    A = [phi1, phi2];
    phi3 = mode_shapes2(:,9);phi4 = mode_shapes2(:,10);
    B = [phi3, phi4];
    angle_rad = subspace(A,B);
    cos_theta1 = cos(angle_rad);
    phi1 = phi(1:32, 4);
    phi2 = phi(1:32, 5);
    A = [phi1, phi2];
    phi3 = mode_shapes2(:,4);phi4 = mode_shapes2(:,5);
    B = [phi3, phi4];
    angle_rad = subspace(A,B);
    cos_theta2 = cos(angle_rad);
    macfinal = [max_MAC(1:3);cos_theta2;max_MAC(6:8);cos_theta1;max_MAC(11:12)];
    feqfinal = [frequency_diff(1:3);mean(frequency_diff(4:5));frequency_diff(6:8);mean(frequency_diff(9:10));frequency_diff(11:12)];
end

